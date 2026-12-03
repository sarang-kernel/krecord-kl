"""Applications toolkit for the residual KL measure of k-record values.

The numerical core (no input or output; numpy, scipy and the library only). The data layer
(`krecord_kl.apps.data`), the report layer (`krecord_kl.apps.report`) and the case studies
(`krecord_kl.apps.cases`) are imported on demand.
"""
from .. import __version__
from .checks import (GateResult, NullCache, StatResult, gate, holm, lag1_rank_test, mann_kendall_test,
                     matched_parents, poisson_dispersion_test, record_count_test, record_trend_test,
                     spacing_test, stable_hash, tie_sensitivity, tie_summary)
from .coords import (KINDS, Coordinate, Quantile, coord_bootstrap, coord_from_counts, coord_from_exceedances,
                     coord_from_fit, coord_from_product_limit, coord_from_sample, coord_from_sequences,
                     coord_from_stopping_counts, coord_value_from_parent, quantile_from_sample)
from .design import (Radius, ReplicateBound, Threshold, binary_kl, efficiency_table, index_offset_table,
                     indistinguishability_radius, np_test_size, pinsker_tv_bound, replicates_lower_bound,
                     return_period_table, threshold_for_information, tk_isolines)
from .extremes import (annual_maxima, record_break_interval, record_break_probability, return_level,
                       return_level_interval, true_exceedance_at_estimate)
from .fitting import (FAMILIES, BootstrapFits, FittedModel, SplicedGPD, StepSurvival, bootstrap_fits,
                      fit_from_records, fit_gpd_tail, fit_parent, fit_rlargest_gev, parent_from_params,
                      period_labels, product_limit_from_records)
from .insurance import (Premium, ecomor_payout, ecomor_premium, lcr_payout, period_order_statistics,
                        simulate_top_claims, year_block_bootstrap)
from .sequences import (STOPPING, CensoredCountError, RecordSequence, coordinate_spacings, count_before_passing,
                        passes, expected_record_count, extract_k_records, record_count_pmf, record_count_variance,
                        simulate_record_values, simulate_sequences)
from .studies import (DESIGNS, ESTIMATORS, ROUTES, CoverageRow, DesignRun, coverage_study, power_study,
                      simulate_destructive_designs)
from .transforms import (FIXED_SENTENCE, ORIENTATION, MeasureEstimate, conditioning_probability,
                         inversion_condition, lower_residual_kl, measure_from_coord, measure_value,
                         retention_from_coord, retention_kl, return_period_measure, threshold_sensitivity)

__all__ = [n for n in dir() if not n.startswith("_")]
