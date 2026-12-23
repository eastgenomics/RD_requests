# Shared by flagstat.py and qc_status.py so both searches cover the same projects
PROJECT_SEARCH = {
    "name": r"^002_26.*_38_CEN$",
    "name_mode": "regexp",
    "created_after": "2026-07-01",
    "created_before": "2026-11-30",
    "describe": {
        "name": True,
    },
}

# Projects to leave out of both searches - excluded because it had known QC issues
PROJECT_FILTERS = [
    {
        "key": ["describe", "name"],
        "mode": "list",
        "pattern": [
            "002_260927_A01303_0858_AHH7Y3DMX2_38_CEN",
            "002_260828_A01295_0842_BHGWWLDMX2_38_CEN"
        ],
        "outcome": "exclude",
    },
]
