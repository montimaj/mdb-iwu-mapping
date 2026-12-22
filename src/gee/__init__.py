"""Google Earth Engine (GEE) data-fetching, asset-ingestion, and Explorer App scripts.

All scripts target Cloud Project `irrigation-status-474718` (overrideable via
`EE_PROJECT`) and publish derived MDB IWU datasets under:
  - GCS staging bucket: `gs://mdb-iwu-mapping-474718/`
  - GEE asset folder:   `projects/irrigation-status-474718/assets/mdb_iwu/`
"""
