from dx_search.configs.flagstat import CONFIG as FLAGSTAT_CONFIG

# One-off search for the failed run 261111_A01295_0876_BHHN5VDMX2 (CEN): its project was renamed from 002 to 003 when
# the run failed, so the usual 002 project search doesn't find it. Writes to its own folder, not output/
CONFIG = {
    **{key: value for key, value in FLAGSTAT_CONFIG.items() if key != "project_filters"},
    "output_file": "output/run_261111_0876/flagstat_files.json",
    "project_search": {
        "name": "003_261111_A01295_0876_BHHN5VDMX2_38_CEN",
        "name_mode": "exact",
        "describe": {"name": True},
    },
}
