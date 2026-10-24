"""Machine-discoverable inputs for the bounded prototype, not draft API v0.1."""
from .core import ARGUMENTS

STRING = {"type": "string"}
COORDINATE = {"type": "string", "pattern": "^(0|[1-9][0-9]*)$", "description": "Zero-based half-open decimal coordinate"}
ROUTE = {"type": "array", "minItems": 1, "maxItems": 1000, "items": {
    "type": "object", "properties": {"segment": STRING, "orientation": {"enum": ["+", "-"]}},
    "required": ["segment", "orientation"], "additionalProperties": False}}
SELECTION = {"type": "object", "properties": {"source_id": STRING, "route": ROUTE},
             "required": ["source_id", "route"], "additionalProperties": False}
FIELDS = {
    "seed_unitig": STRING,
    "position": {"type": "integer", "minimum": 0},
    "sites": {"type": "array", "minItems": 2, "maxItems": 2, "items": {"type": "object", "properties": {"position": {"type": "integer", "minimum": 15}, "base": {"enum": ["A", "C", "G", "T"]}}, "required": ["position", "base"], "additionalProperties": False}},
    "candidate_id": STRING,
    "site_index": {"type": "integer", "enum": [0, 1]},
    "expected_reads_sha256": {"type": "string", "pattern": "^[0-9a-f]{64}$"},
    "read_name": {"type": "string", "minLength": 1, "maxLength": 512},
    "marker_role": {"enum": ["contig", "comparison"]},
    "padding": {"type": "integer", "enum": [50, 100, 250]},
    "marker": {"type": "object", "properties": {key: {"type": "integer", "minimum": 0} for key in ("reference_start", "reference_end", "read_start", "read_end")}, "required": ["reference_start", "reference_end", "read_start", "read_end"], "additionalProperties": False},
    "comparison_contig": {"type": "string", "minLength": 1, "maxLength": 256},
    "cohort_flank_bases": {"type": "integer", "enum": [5000, 20000], "description": "Original pairwise flank span defining the conflicting read cohort; independent of candidate window span."},
    "flank_bases": {"type": "integer", "enum": [5000, 20000]},
    "flank_filter": {"type": "string", "enum": ["all", "primary", "comparison", "conflicting", "insufficient", "unlocalized"]},
    "display_offset": {"type": "integer", "minimum": 0, "maximum": 10000},
    "display_limit": {"type": "integer", "minimum": 1, "maximum": 40},
    "expected_source_revision": STRING, "expected_unitig_source_revision": STRING,
    "expected_context_revision": {"type": "integer", "minimum": 0},
    "expected_unitig_context_revision": {"type": "integer", "minimum": 0},
    "group_id": STRING,
    "directory": STRING,
    "region": {"type": "object", "properties": {"reference": STRING, "start": {"type": "integer", "minimum": 0}, "end": {"type": "integer", "minimum": 1}}, "required": ["reference", "start", "end"], "additionalProperties": False},
    "verify": {"type": "boolean"},
    "paths": {"type": "array", "minItems": 1, "maxItems": 50, "items": STRING},
    "align": {"type": "boolean"},
    "selections": {"type": "array", "minItems": 1, "maxItems": 20, "items": {"type": "object", "properties": {"segment": STRING, "orientation": {"enum": ["+", "-"]}, "start": {"type": "integer", "minimum": 0, "maximum": 10**15}, "end": {"type": "integer", "minimum": 0, "maximum": 10**15}}, "required": ["segment"], "additionalProperties": False}},
    "node_ids": {"type": "array", "maxItems": 3000, "items": STRING},
    "primary_node_ids": {"type": "array", "maxItems": 3000, "items": STRING},
    "secondary_node_ids": {"type": "array", "maxItems": 3000, "items": STRING},
    "job_id": STRING,
    "walk_id": STRING, "sample_id": STRING,
    "walk_offset": {"type": "integer", "minimum": 0, "maximum": 1000000000},
    "sample_offset": {"type": "integer", "minimum": 0, "maximum": 1000000000},
    "walk_limit": {"type": "integer", "minimum": 1, "maximum": 100},
    "primary_source_id": STRING, "secondary_source_id": STRING,
    "context": {"type": "object", "properties": {key: STRING for key in ("sample_id", "assembly_run_id", "producer", "product", "collection_id", "reference_id", "reference_digest")}, "additionalProperties": False},
    "anchors": {"type": "array", "maxItems": 256, "items": {"type": "object", "properties": {"primary": STRING, "secondary": STRING}, "required": ["primary", "secondary"], "additionalProperties": False}},
    "unitig_source_id": STRING, "source_id": STRING, "target_source_id": STRING, "id": STRING, "name": STRING,
    "mode": {"enum": ["assembly", "pangenome"]}, "text": STRING, "seed": STRING,
    "component_id": STRING, "offset": {"type": "integer", "minimum": 0, "maximum": 1000000000},
    "limit": {"type": "integer", "minimum": 1, "maximum": 200},
    "max_nodes": {"type": "integer", "minimum": 1, "maximum": 3000},
    "max_edges": {"type": "integer", "minimum": 0, "maximum": 10000},
    "route": ROUTE, "max_bases": {"type": "integer", "minimum": 1, "maximum": 1000000},
    "segment": STRING, "start": COORDINATE, "end": COORDINATE,
    "max_candidates": {"type": "integer", "minimum": 1, "maximum": 500},
    "left": SELECTION, "right": SELECTION, "preview_digest": STRING, "idempotency_key": STRING,
    "title": STRING, "question": STRING, "state": {"type": "object"},
    "expected_primary_context_revision": {"type": "integer", "minimum": 0},
    "expected_secondary_context_revision": {"type": "integer", "minimum": 0},
    "expected_revision": {"type": "integer", "minimum": 0}, "capsule": {"type": "object"},
}
DESCRIPTIONS = {
    "query_unitig_neighbors": "Inspect physical unitig neighbors, sampled exact flanking anchors, original imported read spans and selected-contig correspondences. No unique-origin or scaffolding assertion.",
    "query_unitig_neighbor_alignment": "Compare original unitig, contig and read bases at a native unitig position using consistent reported CIGAR projections; ambiguous rows remain missing.",
    "query_read_copies": "Search bound same-run contig and unitig sequences for paired exact site signatures; compare original conflicting reads using quality-checked outer flanks. Candidate representations are not independent copies or unique origin assignments.",
    "query_read_copy_alignment": "Inspect actual candidate, primary, comparison and original read bases around a verified copy signature site, with native coordinates and qualities.",
    "query_read_marker_alignment": "Inspect a verified flank marker using actual read bases and bounded contig windows. Source and read-checksum bound; exact unique anchors locate the other contig. No error or origin call.",
    "import_read_evidence": "Snapshot a bounded source-bound HiFi FASTQ bundle with verified checksum, recruitment provenance and same-run context; requires local-file, write and disclosure grants.",
    "query_read_support": "Compare each imported HiFi read once against exact shared-flank CTG/UTG alleles. Unique flanks are local to the two segments, not genome uniqueness; no genotype call. Optional bounded display alignment.",
    "query_unitig_dotplot": "Align two source-qualified native CTG/UTG intervals with minimap2; requires matching immutable source and same-run context revisions. Maximum 250000 bp per row.",
    "query_unitig_alignment": "Inspect or align two source-qualified CTG/UTG intervals with MAFFT; crop in native coordinates before orientation. Requires current source/context revisions; maximum 2000 bp per row.",
    "query_utg_intervals": "Nominate HiFiASM unitig contributors using indexed A records and validate bounded native intervals with minimap2. Requires prepared evidence for both same-sample/run sources.",
    "query_overview": "Whole-source component aggregates with observed reference groups and all unassigned components. Paged drill-down; reference anchor discovery is bounded, never inferred chromosome identity.",
    "query_sequence_dotplot": "Align 2–6 bounded native contig intervals pairwise with local minimap2 asm5. Includes reverse-strand and split mappings; no validated joins or homology claim.",
    "import_reference_evidence": "Prepare a bounded local Chromosort evidence cache bound by exact reconstructed FASTA checksum; requires local-file/write grants.",
    "query_reference_evidence": "Query source-bound reference mapping blocks and processing decisions; optional region includes unselected contigs without adding graph links.",
    "query_overlaps": "Inspect bounded full-source physical-end connections and original overlap claims; optionally compare oriented suffix/prefix bases literally. No scaffolding validation.",
    "query_selection_alignment": "Inspect bounded native segment intervals from inline or indexed sources; optionally align with local MAFFT. Independent rows, not spelled paths or a homology claim.",
    "discover_local_graphs": "Preview GFA/GFA.gz files at explicitly supplied local files or folders. Requires local-file and disclosure launch grants.",
    "start_local_graph_import": "Start a background batch of selected local GFA files. Requires local-file, write and disclosure grants; source files remain unchanged.",
    "inspect_local_graph_import": "Read the latest or specified local file import job without starting work. Requires local-file and disclosure grants.",
    "cancel_local_graph_import": "Request cancellation at safe indexing checkpoints; already published sources remain imported. Requires local-file, write and disclosure grants.",
    "prepare_graph_evidence": "Start or reuse cancellable local evidence preparation. One active job per project; creates a derived cache and requires write and disclosure grants.",
    "inspect_graph_evidence": "Read preparation state and phase-specific source-byte progress without building an index. Requires disclosure grant.",
    "cancel_graph_evidence": "Cancel a specific evidence job; completed caches are retained. Requires write and disclosure grants.",
    "query_graph_evidence": "Read bounded source P/W walks, explicit W sample membership, reported depth and rGFA reference tags. Source assertions, not inferred paths or validated alignments.",
    "query_walk": "Page ordered source P/W walk occurrences; clipped routes do not imply connectivity.",
    "suggest_comparison_anchors": "Suggest globally unique equal rank-zero rGFA intervals for an eligible exact-reference pangenome pair, restricted to requested nodes. Requires user confirmation before saving.",
    "set_source_context": "Organize an immutable source with editable, revision-checked sample/run or collection/reference metadata.",
    "query_comparison_anchors": "Check explicit same-run HiFiASM or exact-reference pangenome provenance and retrieve active user-asserted segment anchors.",
    "save_comparison_anchors": "Save up to 256 one-to-one, user-asserted segment anchors for an eligible pair with revision checking. Not sequence alignment.",
    "capabilities": "Discover supported bounded operations, coordinate convention, limits and launch grants.",
    "inspect_project": "List imported sources and saved investigations in this local project.",
    "import_gfa": "Snapshot up to 4 MiB of GFA text. No filesystem paths. Sources remain immutable.",
    "inspect_source": "Inspect source identity, paths and unsupported semantics.",
    "query_components": "Browse disconnected supported-link components with complete counts. Components are not automatically chromosomes or contigs.",
    "query_neighborhood": "Return bounded topology around a segment, or a bounded overview. Inspect omissions before interpreting.",
    "extract_sequence": "Spell an explicit oriented route using 0M or sequence-verified simple kM overlaps.",
    "project_selection": "Find literal ACGT matches of a source segment interval in target segments in both orientations. Not native lift-over or copy identity.",
    "compare_sequences": "Compare two explicitly selected route sequences. Equality is not an alignment or biological correspondence.",
    "import_annotations": "Import segment-native GFF3, preserving raw attributes. Sequence IDs must belong to the source.",
    "fetch_features": "Fetch segment-native annotations over a half-open interval. Missing annotation differs from no overlapping feature.",
    "preview_proposal": "Validate and preview a finite draft route without changing its source.",
    "materialize_proposal": "Publish a sequence-valid draft with a matching preview digest and retry key. No biological correctness designation.",
    "save_observation": "Save title, question and evidence/view state with optimistic revision checking.",
    "read_investigation": "Resume saved state and evidence by investigation ID.",
    "export_investigation": "Export an included-source capsule. Prototype includes the entire project source catalog; disclosure grant required.",
    "import_investigation": "Verify and reopen a previously exported capsule.",
    "load_demo": "Load small, explicitly synthetic examples for one mode.",
}


def input_schema(operation):
    required, optional = ARGUMENTS.get(operation, ({"mode"}, set()))
    fields = {key: FIELDS[key] for key in sorted(required | optional)}
    if operation in ("query_unitig_neighbors", "query_unitig_neighbor_alignment", "query_unitig_dotplot", "query_unitig_alignment", "query_read_support", "query_read_marker_alignment", "query_read_copies", "query_read_copy_alignment"):
        properties = {"source_id": STRING, "segment": STRING,
                      "start": {"type": "integer", "minimum": 0, "maximum": 10**15},
                      "end": {"type": "integer", "minimum": 1, "maximum": 10**15}}
        if operation in ("query_unitig_alignment", "query_read_support", "query_read_marker_alignment", "query_read_copies", "query_read_copy_alignment"):
            properties["orientation"] = {"enum": ["+", "-"]}
        fields["selections"] = {"type": "array", "minItems": 2, "maxItems": 2,
            "items": {"type": "object", "properties": properties, "required": ["source_id", "segment"], "additionalProperties": False}}
    if operation == "query_utg_intervals":
        fields["node_ids"] = {"type": "array", "minItems": 1, "maxItems": 3, "uniqueItems": True, "items": STRING}
    if operation == "query_overview":
        fields["limit"] = {"type": "integer", "minimum": 1, "maximum": 100}
    if operation == "query_sequence_dotplot":
        fields["selections"] = {"type": "array", "minItems": 2, "maxItems": 6, "items": {
            "type": "object", "properties": {"segment": STRING, "start": {"type": "integer", "minimum": 0, "maximum": 10**15}, "end": {"type": "integer", "minimum": 1, "maximum": 10**15}},
            "required": ["segment"], "additionalProperties": False}}
    if operation == "query_reference_evidence":
        fields["node_ids"] = {"type": "array", "maxItems": 20, "items": STRING}
        fields["limit"] = {"type": "integer", "minimum": 1, "maximum": 1000}
    if operation == "query_overlaps":
        fields["node_ids"] = {"type": "array", "minItems": 1, "maxItems": 20, "items": STRING}
    if operation == "query_walk":
        fields["limit"] = {"type": "integer", "minimum": 1, "maximum": 1000}
    if operation == "extract_sequence":
        fields["max_bases"] = {"type": "integer", "minimum": 1, "maximum": 100000}
    return {"type": "object", "properties": fields,
            "required": sorted(required), "additionalProperties": False}
