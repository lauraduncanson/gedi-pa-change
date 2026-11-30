cwlVersion: v1.2
$graph:
- class: Workflow
  label: gedi-pa-change-label-tile
  doc: Footprint-level disturbance labels (JRC TMF v1.2025 + UMD GFC lossyear, 0.5
    ha patch filter, 2-of-9 rule) for one 1-degree tile of drift-corrected GEDI shots,
    plus per-1 km-cell disturbed-pixel counts.
  id: gedi-pa-change-label-tile
  inputs:
    tile:
      doc: Tile id, e.g. S03_W060
      label: Tile id
      type: string
    shots:
      doc: s3:// URL of the tile's shots_<tile>.parquet from the drift-v1 extraction
      label: Shot file
      type: string
  outputs:
    out:
      type: Directory
      outputSource: process/outputs_result
  steps:
    process:
      run: '#main'
      in:
        tile: tile
        shots: shots
      out:
      - outputs_result
- class: CommandLineTool
  id: main
  requirements:
    DockerRequirement:
      dockerPull: ghcr.io/lauraduncanson/gedi-pa-change-label-tile:main
    NetworkAccess:
      networkAccess: true
    ResourceRequirement:
      ramMin: 8192
      coresMin: 2
      outdirMax: 2048
  baseCommand: label_tile.py
  inputs:
    tile:
      type: string
      inputBinding:
        position: 1
        prefix: --tile
    shots:
      type: string
      inputBinding:
        position: 2
        prefix: --shots
  outputs:
    outputs_result:
      outputBinding:
        glob: ./output*
      type: Directory
s:author:
- class: s:Person
  s:name: Laura Duncanson
s:contributor:
- class: s:Person
  s:name: Laura Duncanson
s:citation: https://github.com/lauraduncanson/gedi-pa-change.git
s:codeRepository: https://github.com/lauraduncanson/gedi-pa-change.git
s:commitHash: 34c3dc89472b39404befc5556ecf93c3eecbba75
s:dateCreated: 2026-11-30
s:license: https://raw.githubusercontent.com/lauraduncanson/gedi-pa-change/refs/heads/main/LICENSE
s:softwareVersion: 1.0.0
s:version: v2
s:releaseNotes: v2 = v1 code with libexpat1 in the image (v1 image failed to import
  rasterio on DPS)
s:keywords: ogc, gedi, disturbance
$namespaces:
  s: https://schema.org/
$schemas:
- https://raw.githubusercontent.com/schemaorg/schemaorg/refs/heads/main/data/releases/9.0/schemaorg-current-http.rdf
