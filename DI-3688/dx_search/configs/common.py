# Shared by flagstat.py and qc_status.py so both searches cover the same projects
PROJECT_SEARCH = {
    "name": r"^002_26.*_38_TWE$",
    "name_mode": "regexp",
    "created_after": "2026-07-01",
    "created_before": "2026-11-30",
    "describe": {
        "name": True,
    },
}

# Projects to leave out of both searches, by exact project name
PROJECT_FILTERS = [
    {
        "key": ["describe", "name"],
        "mode": "list",
        "pattern": [
            "002_261029_A01295_0867_BHHN7LDMX2_38_TWE",
        ],
        "outcome": "exclude",
    },
]