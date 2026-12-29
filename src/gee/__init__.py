"""Google Earth Engine (GEE) data-fetching, asset-ingestion, and Explorer App scripts.

All scripts target Cloud Project `mdb-iwu` (overrideable via
`EE_PROJECT`) and publish derived MDB IWU datasets under:
  - GCS staging bucket: `gs://mdb-iwu-staging/`
  - GEE asset root:     `projects/mdb-iwu/assets/`
"""
