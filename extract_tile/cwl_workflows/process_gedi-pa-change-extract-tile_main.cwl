cwlVersion: v1.2
$graph:
- class: Workflow
  label: gedi-pa-change-extract-tile
  doc: Extracts quality-filtered, power-beam, growing-season GEDI shots for one 1-degree
    tile of gedi-tiled-v3 and aggregates them to 1 km EASE2 cells for T1 (2019-2021)
    and T2 (2024-2026).
  id: gedi-pa-change-extract-tile
  inputs:
    tile:
      doc: Tile id in gedi-tiled-v3, e.g. S13_E028
      label: Tile id
      type: string
    leafoff_rule:
      doc: eq0 = leaf_off_flag 0 only (drift-v1 rule; drops flag 255); keep_fill =
        keep flag 255, evergreen PFTs ignore the flag, others drop flag 1 (Laura,
        2026-12-01)
      label: Leaf-off rule (eq0 or keep_fill)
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
        leafoff_rule: leafoff_rule
      out:
      - outputs_result
- class: CommandLineTool
  id: main
  requirements:
    DockerRequirement:
      dockerPull: ghcr.io/lauraduncanson/gedi-pa-change-extract-tile:main
    NetworkAccess:
      networkAccess: true
    ResourceRequirement:
      ramMin: 8192
      coresMin: 2
      outdirMax: 4096
  baseCommand: extract_tile.py
  inputs:
    tile:
      type: string
      inputBinding:
        position: 1
        prefix: --tile
    leafoff_rule:
      type: string
      inputBinding:
        position: 2
        prefix: --leafoff_rule
  outputs:
    outputs_result:
      outputBinding:
        glob: ./output*
      type: Directory
s:author:
- class: s:Person
  s:name: lauraiduncanson
s:contributor:
- class: s:Person
  s:name: lauraiduncanson
s:citation: https://github.com/lauraiduncanson/gedi-pa-change.git
s:codeRepository: https://github.com/EDIT_ME/gedi-pa-change.git
s:commitHash: 4057e26a86000416a0c70e82062c0e718738d1d4
s:dateCreated: 2026-12-02
s:license: https://raw.githubusercontent.com/EDIT_ME/gedi-pa-change/refs/heads/main/LICENSE
s:softwareVersion: 1.0.0
s:version: leafoff-v1
s:releaseNotes: None
s:keywords: ogc, gedi, protected areas
$namespaces:
  s: https://schema.org/
$schemas:
- https://raw.githubusercontent.com/schemaorg/schemaorg/refs/heads/main/data/releases/9.0/schemaorg-current-http.rdf
