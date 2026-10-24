"""Shared operation dispatch and explicit local launch grants."""
from .demo import load_demo
from chromosort._assembly.core import DomainError

READ_OPERATIONS = {"query_unitig_neighbors", "query_unitig_neighbor_alignment", "query_read_copies", "query_read_copy_alignment", "query_read_marker_alignment", "query_read_support", "query_unitig_dotplot", "query_unitig_alignment", "query_utg_intervals", "query_overview", "query_sequence_dotplot", "query_reference_evidence", "query_overlaps", "query_selection_alignment", "discover_local_graphs", "inspect_local_graph_import", "inspect_graph_evidence", "capabilities", "inspect_project", "inspect_source", "query_comparison_anchors", "query_graph_evidence", "query_walk", "suggest_comparison_anchors", "query_components", "query_neighborhood",
                   "extract_sequence", "project_selection", "compare_sequences", "fetch_features",
                   "preview_proposal", "read_investigation", "export_investigation"}
WRITE_OPERATIONS = {"import_read_evidence", "import_reference_evidence", "start_local_graph_import", "cancel_local_graph_import", "prepare_graph_evidence", "cancel_graph_evidence", "set_source_context", "save_comparison_anchors", "import_gfa", "import_annotations", "materialize_proposal", "save_observation",
                    "import_investigation", "load_demo"}
# Saved state, graph records and capsules can embed sequence. Conservatively require
# disclosure permission for every domain read other than the capability list.
SEQUENCE_OPERATIONS = (READ_OPERATIONS | WRITE_OPERATIONS) - {"capabilities"}
LOCAL_FILE_OPERATIONS = {"import_read_evidence", "import_reference_evidence", "discover_local_graphs", "start_local_graph_import", "inspect_local_graph_import", "cancel_local_graph_import"}
OPERATIONS = READ_OPERATIONS | WRITE_OPERATIONS


def dispatch(project, operation, arguments, allow_write=True, allow_sequence=True, allow_local_files=False):
    if not isinstance(operation, str) or operation not in OPERATIONS:
        raise DomainError("UNKNOWN_OPERATION", "Operation is not supported by this prototype")
    if not isinstance(arguments, dict):
        raise DomainError("INVALID_ARGUMENT", "arguments must be an object")
    if operation in LOCAL_FILE_OPERATIONS and not allow_local_files:
        raise DomainError("NOT_AUTHORIZED", "Local file imports require the local explorer or --allow-local-files launch grant")
    if operation in WRITE_OPERATIONS and not allow_write:
        raise DomainError("NOT_AUTHORIZED", "Relaunch with --allow-write to permit project changes")
    if operation in SEQUENCE_OPERATIONS and not allow_sequence:
        raise DomainError("NOT_AUTHORIZED", "Relaunch with --allow-sequence to permit project data disclosure")
    if operation == "load_demo":
        if set(arguments) - {"mode"}:
            raise DomainError("INVALID_ARGUMENT", "load_demo accepts only mode")
        with project.transaction():
            return load_demo(project, arguments.get("mode", "assembly"))
    result = project.call(operation, arguments)
    if operation == "capabilities":
        result = dict(result)
        result["launch_grant"] = {"write": allow_write, "sequence_disclosure": allow_sequence, "local_files": allow_local_files}
        result["transport_operations"] = sorted(op for op in OPERATIONS
            if (allow_write or op not in WRITE_OPERATIONS) and (allow_sequence or op not in SEQUENCE_OPERATIONS) and (allow_local_files or op not in LOCAL_FILE_OPERATIONS))
    return result


def envelope(project, operation, arguments, **grant):
    try:
        return {"ok": True, "result": dispatch(project, operation, arguments, **grant)}
    except DomainError as exc:
        return {"ok": False, "error": {"code": exc.code, "message": exc.message,
                                        "details": getattr(exc, "details", {})}}
