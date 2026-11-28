"""Dynamic HRV metrics reference package (PFC_asym, LH-PAC, OTIA, SBF, ERT)."""

from .baselines import compute_all_metrics, compute_baselines
from .cohorts import (
    evaluate_cohort_hierarchy,
    process_rr_csv_manifest,
    process_shhs_edf_manifest,
    process_wfdb_cohort,
)
from .ert import compute_ert
from .lhpac import compute_lhpac, compute_lhpac_robust, lhpac_with_iaaft
from .otia import compute_otia
from .pfc import compute_pfc, compute_pfc_multilag, pfc_with_iaaft
from .preprocessing import (
    clean_rr_intervals,
    detect_rpeaks_from_ecg,
    extract_clean_windows,
    filter_windows_by_sleep_stage,
    load_wfdb_rr,
    parse_nsrr_xml_stages,
    read_edf_channel,
    refine_rpeaks_parabolic,
    select_quiescent_windows,
    write_minimal_edf,
)
from .sbf import compute_sbf
from .stats import (
    bh_fdr,
    cliffs_delta,
    compute_icc_1_1,
    continuous_nri,
    delong_roc_test,
    evaluate_nested_cv,
    evaluate_repeated_nested_cv,
    harrell_c_index,
    paired_bootstrap_c_index,
)
from .surrogates import (
    circular_shift_surrogates,
    iaaft_surrogate,
    phase_randomized_surrogate,
)

__all__ = [
    "bh_fdr",
    "circular_shift_surrogates",
    "clean_rr_intervals",
    "cliffs_delta",
    "compute_all_metrics",
    "compute_baselines",
    "compute_ert",
    "compute_icc_1_1",
    "compute_lhpac",
    "compute_lhpac_robust",
    "compute_otia",
    "compute_pfc",
    "compute_pfc_multilag",
    "compute_sbf",
    "continuous_nri",
    "delong_roc_test",
    "detect_rpeaks_from_ecg",
    "evaluate_cohort_hierarchy",
    "evaluate_nested_cv",
    "evaluate_repeated_nested_cv",
    "extract_clean_windows",
    "filter_windows_by_sleep_stage",
    "harrell_c_index",
    "iaaft_surrogate",
    "lhpac_with_iaaft",
    "load_wfdb_rr",
    "paired_bootstrap_c_index",
    "parse_nsrr_xml_stages",
    "pfc_with_iaaft",
    "phase_randomized_surrogate",
    "process_rr_csv_manifest",
    "process_shhs_edf_manifest",
    "process_wfdb_cohort",
    "read_edf_channel",
    "refine_rpeaks_parabolic",
    "select_quiescent_windows",
    "write_minimal_edf",
]
