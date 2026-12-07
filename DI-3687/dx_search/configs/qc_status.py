from dx_search.configs.common import PROJECT_FILTERS, PROJECT_SEARCH

CONFIG = {
    "log_level": "INFO",
    "output_file": "output/qc_status_files.json",
    "project_search": PROJECT_SEARCH,
    "project_filters": PROJECT_FILTERS,
    # <run>_QC_Status.xlsx sits in the root of each b38 project
    "file_search": {
        "classname": "file",
        # Root only, so a copy in a subfolder (e.g. a test folder) can't be picked by the per-project deduplication
        "folder": "/",
        "recurse": False,
        "name": r"(?i)_QC_Status\.xlsx$",
        "name_mode": "regexp",
        "describe": {
            "folder": True,
            "name": True,
            "created": True,
            "modified": True,
            "size": True,
            "archivalState": True,
        },
    },
    "deduplicate": {
        "group_by": {
            "key": ["project"],
        },
    },
}
