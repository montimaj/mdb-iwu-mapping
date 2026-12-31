"""Upload staged COGs/tables to GCS and ingest into Google Earth Engine assets.

Reads `data/processed/gee_staging/gee_asset_manifest.json` produced by
`src/gee/export_gee_assets.py`, uploads every COG and table to GCS bucket
`gs://mdb-iwu-staging/`, creates GEE folders/collections under
`projects/mdb-iwu/assets/`, submits `ee.data.startIngestion`
(preserving exact band IDs, per-band pyramiding policies, timestamps, and
properties) and `ee.data.startTableIngestion`, waits for all tasks to finish,
and sets public read ACLs (`all_users_can_read: true`) across every asset so
the published Earth Engine App works cleanly for anonymous viewers.

Usage:
    python -m src.gee.upload_gee_assets
    python -m src.gee.upload_gee_assets --overwrite
    python -m src.gee.upload_gee_assets --acl-only
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
from pathlib import Path
import time
from typing import Dict, List, Set

import ee
from google.cloud import storage

from src import config as cfg


def _ensure_bucket(project: str, bucket_name: str) -> storage.Bucket:
    client = storage.Client(project=project)
    bucket = client.lookup_bucket(bucket_name)
    if bucket is None:
        bucket = client.bucket(bucket_name)
        bucket.storage_class = "STANDARD"
        bucket = client.create_bucket(bucket, location="US")
        print(f"[GEE-UPLOAD] Created GCS bucket gs://{bucket_name} (US).", flush=True)
    return bucket


def _upload_file_to_gcs(bucket: storage.Bucket, local_path: Path, blob_name: str, overwrite: bool = False) -> str:
    local_size = local_path.stat().st_size
    if not overwrite:
        existing = bucket.get_blob(blob_name)
        if existing is not None and existing.size == local_size:
            return f"gs://{bucket.name}/{blob_name}"
    blob = bucket.blob(blob_name, chunk_size=4 * 1024 * 1024)
    blob.upload_from_filename(str(local_path), timeout=600)
    return f"gs://{bucket.name}/{blob_name}"


def _ensure_ee_container(asset_id: str, asset_type: str) -> None:
    try:
        ee.data.getAsset(asset_id)
    except ee.EEException:
        ee.data.createAsset({"type": asset_type}, asset_id)
        print(f"[GEE-UPLOAD] Created EE {asset_type}: {asset_id}", flush=True)


def _asset_exists(asset_id: str) -> bool:
    try:
        ee.data.getAsset(asset_id)
        return True
    except ee.EEException:
        return False


def _set_public_acl(asset_id: str) -> None:
    ee.data.setAssetAcl(asset_id, {"all_users_can_read": True})


def _submit_image_ingest(item: Dict, bucket_name: str, overwrite: bool) -> str | None:
    asset_id = item["asset_id"]
    if not overwrite and _asset_exists(asset_id):
        return None
    gcs_uri = f"gs://{bucket_name}/{item['gcs_blob']}"
    bands = [
        {
            "id": b_name,
            "tilesetId": "ts0",
            "tilesetBandIndex": idx,
            "pyramidingPolicy": ppol,
        }
        for idx, (b_name, ppol) in enumerate(item["bands"])
    ]
    manifest: Dict[str, object] = {
        "name": asset_id,
        "tilesets": [{"id": "ts0", "sources": [{"uris": [gcs_uri]}]}],
        "bands": bands,
        "pyramidingPolicy": "MODE" if item.get("categorical") else "MEAN",
        "properties": item.get("properties", {}),
    }
    if item.get("start_time"):
        manifest["startTime"] = item["start_time"]
    if item.get("end_time"):
        manifest["endTime"] = item["end_time"]
    if "nodata_value" in item:
        manifest["missingData"] = {"values": [item["nodata_value"]]}

    req_id = ee.data.newTaskId()[0]
    resp = ee.data.startIngestion(request_id=req_id, params=manifest, allow_overwrite=overwrite)
    return resp["name"]


def _submit_table_ingest(item: Dict, bucket_name: str, overwrite: bool) -> str | None:
    asset_id = item["asset_id"]
    if not overwrite and _asset_exists(asset_id):
        return None
    gcs_uri = f"gs://{bucket_name}/{item['gcs_blob']}"
    manifest: Dict[str, object] = {
        "name": asset_id,
        "sources": [{"uris": [gcs_uri]}],
    }
    req_id = ee.data.newTaskId()[0]
    resp = ee.data.startTableIngestion(request_id=req_id, params=manifest, allow_overwrite=overwrite)
    return resp["name"]


def _poll_operations(op_names: Dict[str, str], poll_interval: float = 10.0) -> None:
    """Wait until all submitted Earth Engine ingestion operations terminate."""
    if not op_names:
        print("[GEE-UPLOAD] Zero new ingestion tasks needed (all assets already exist).", flush=True)
        return
    pending: Set[str] = set(op_names.keys())
    failed: List[str] = []
    t0 = time.time()
    print(f"[GEE-UPLOAD] Polling {len(pending)} Earth Engine ingestion operations...", flush=True)
    while pending:
        done_now = []
        running = 0
        queued = 0
        for op in list(pending):
            st = ee.data.getOperation(op)
            if st.get("done"):
                done_now.append(op)
                if "error" in st:
                    failed.append(f"{op_names[op]}: {st['error']}")
            else:
                meta_state = st.get("metadata", {}).get("state", "")
                if meta_state == "RUNNING":
                    running += 1
                else:
                    queued += 1
        for op in done_now:
            pending.remove(op)
        completed = len(op_names) - len(pending) - len(failed)
        print(
            f"  [GEE-UPLOAD] {time.time() - t0:5.0f}s | done={completed}/{len(op_names)} "
            f"running={running} queued={queued} failed={len(failed)}",
            flush=True,
        )
        if pending:
            time.sleep(poll_interval)
    if failed:
        raise RuntimeError("GEE ingestion failures:\n" + "\n".join(failed))
    print(f"[GEE-UPLOAD] All {len(op_names)} ingestion tasks SUCCEEDED!", flush=True)


def set_all_public_acls(manifest: Dict) -> None:
    """Recursively set `all_users_can_read: true` on folder, collections, images, and tables."""
    targets: List[str] = []
    if not manifest["asset_root"].rstrip("/").endswith("/assets"):
        targets.append(manifest["asset_root"])
    targets.extend(manifest["collections"])
    targets.extend(item["asset_id"] for item in manifest["tables"])
    # Also set on top-level static images (not inside collections)
    col_prefixes = tuple(c + "/" for c in manifest["collections"])
    for item in manifest["images"]:
        aid = item["asset_id"]
        if not aid.startswith(col_prefixes):
            targets.append(aid)

    print(f"[GEE-UPLOAD] Setting public read ACL on {len(targets)} top-level GEE assets...", flush=True)
    with ThreadPoolExecutor(max_workers=8) as pool:
        futs = {pool.submit(_set_public_acl, aid): aid for aid in targets}
        for fut in as_completed(futs):
            fut.result()
    print("[GEE-UPLOAD] Public read ACLs verified on folder, collections, static images, and tables.", flush=True)


def upload_and_ingest(
    manifest_path: Path | None = None,
    overwrite: bool = False,
    acl_only: bool = False,
    workers: int = 8,
) -> None:
    mpath = manifest_path or (cfg.GEE_STAGING_DIR / "gee_asset_manifest.json")
    manifest = json.loads(mpath.read_text(encoding="utf-8"))
    project = manifest["project"]
    bucket_name = manifest["gcs_bucket"]

    ee.Initialize(project=project)
    if acl_only:
        set_all_public_acls(manifest)
        return

    # 1. Ensure GCS bucket & upload all COGs and tables in parallel
    bucket = _ensure_bucket(project, bucket_name)
    all_files = manifest["images"] + manifest["tables"]
    t0 = time.time()
    print(f"[GEE-UPLOAD] Uploading {len(all_files)} files to gs://{bucket_name}/ ...", flush=True)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futs = {
            pool.submit(_upload_file_to_gcs, bucket, Path(item["local_path"]), item["gcs_blob"], overwrite): item["gcs_blob"]
            for item in all_files
        }
        for i, fut in enumerate(as_completed(futs), 1):
            fut.result()
            if i % 25 == 0 or i == len(all_files):
                print(f"  [GEE-UPLOAD] GCS upload {i}/{len(all_files)} ({time.time() - t0:.1f}s)", flush=True)

    # 2. Ensure GEE folder (if nested) & ImageCollections exist
    if not manifest["asset_root"].rstrip("/").endswith("/assets"):
        _ensure_ee_container(manifest["asset_root"], "FOLDER")
    for col_id in manifest["collections"]:
        _ensure_ee_container(col_id, "IMAGE_COLLECTION")

    # 3. Submit table ingestions + image ingestions
    op_names: Dict[str, str] = {}
    for item in manifest["tables"]:
        op = _submit_table_ingest(item, bucket_name, overwrite=overwrite)
        if op:
            op_names[op] = item["asset_id"]
    for item in manifest["images"]:
        op = _submit_image_ingest(item, bucket_name, overwrite=overwrite)
        if op:
            op_names[op] = item["asset_id"]

    # 4. Poll until every asset finishes ingesting
    _poll_operations(op_names, poll_interval=10.0)

    # 5. Make every asset publicly readable for anonymous GEE App viewers
    set_all_public_acls(manifest)


def main() -> int:
    ap = argparse.ArgumentParser(description="Upload staged COGs/tables to GCS and ingest into GEE.")
    ap.add_argument("--overwrite", action="store_true", help="Overwrite existing GEE assets.")
    ap.add_argument("--acl-only", action="store_true", help="Only update public read ACLs.")
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args()
    upload_and_ingest(overwrite=args.overwrite, acl_only=args.acl_only, workers=args.workers)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
