#!/usr/bin/env python3
"""Focused synthetic-only validation for S4-1 diffusion/ENC response."""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
import platform
import subprocess
import sys

import numpy as np
import scipy
from scipy.special import ndtr

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from studies.energy_resolution.response import (  # noqa: E402
    ENC_E_RMS,
    NOMINAL_REGION_FRACTION,
    REGION_SENSITIVITY_FRACTIONS,
    ChargeCloud,
    RectCell,
    SyntheticEvent,
    allocate_multinomial,
    cloud_probabilities,
    enc_variance_fixed_m,
    enc_variance_variable_m,
    gaussian_rect_probability,
    run_response,
    select_region,
    validate_cells,
)
from studies.energy_resolution.transport import TransportPoint  # noqa: E402


class Audit:
    def __init__(self) -> None:
        self.checks = 0
        self.rows = []

    def check(self, condition: bool, name: str) -> None:
        self.checks += 1
        if not condition:
            raise AssertionError(name)

    def reject(self, function, expected: str, name: str) -> None:
        self.checks += 1
        try:
            function()
        except (ValueError, TypeError) as error:
            if expected not in str(error):
                raise AssertionError(f"{name}: wrong rejection: {error}") from error
        else:
            raise AssertionError(f"{name}: input was not rejected")

    def statistic(self, category: str, name: str, observed: float, expected: float,
                  standard_error: float | None = None) -> None:
        z = None if standard_error is None or standard_error == 0 else (
            observed - expected) / standard_error
        self.rows.append({
            "category": category, "statistic": name, "observed": observed,
            "expected": expected, "standard_error": standard_error, "z": z,
        })

    def distribution(self, category: str, name: str, values: np.ndarray,
                     expected_mean: float, expected_variance: float,
                     batches: int = 20) -> None:
        values = np.asarray(values, dtype=np.float64)
        chunks = np.array_split(values, batches)
        means = np.array([np.mean(chunk) for chunk in chunks])
        variances = np.array([np.var(chunk, ddof=1) for chunk in chunks])
        mean = float(np.mean(values))
        variance = float(np.var(values, ddof=1))
        mean_se = float(np.std(means, ddof=1) / math.sqrt(batches))
        variance_se = float(np.std(variances, ddof=1) / math.sqrt(batches))
        self.statistic(category, f"{name}_mean", mean, expected_mean, mean_se)
        self.statistic(category, f"{name}_variance", variance, expected_variance, variance_se)
        self.check(abs(mean - expected_mean) <= 8 * mean_se,
                   f"{name} mean within 8 batch standard errors")
        self.check(abs(variance - expected_variance) <= 8 * variance_se,
                   f"{name} variance within 8 batch standard errors")

    def covariance(self, category: str, name: str, x: np.ndarray, y: np.ndarray,
                   expected: float, batches: int = 20) -> None:
        x_chunks = np.array_split(x, batches)
        y_chunks = np.array_split(y, batches)
        estimates = np.array([
            np.cov(x_chunk, y_chunk, ddof=1)[0, 1]
            for x_chunk, y_chunk in zip(x_chunks, y_chunks)
        ])
        observed = float(np.cov(x, y, ddof=1)[0, 1])
        standard_error = float(np.std(estimates, ddof=1) / math.sqrt(batches))
        self.statistic(category, name, observed, expected, standard_error)
        self.check(abs(observed - expected) <= 8 * standard_error,
                   f"{name} within 8 batch standard errors")


def make_transport(ct: float = 1.25, cl: float = 0.8, vd: float = 0.25) -> TransportPoint:
    return TransportPoint(
        gas="Ar", pressure_bar=1.0, temperature_K=293.15,
        field_V_per_cm=200.0, vd_cm_per_us=vd,
        CT_mm_per_sqrt_cm=ct, CL_mm_per_sqrt_cm=cl,
        source_id="synthetic-test-only-not-a-physical-gas-point", synthetic=True,
    ).validate()


def point_event(event_id: str, counts: list[int], cells: list[RectCell]) -> SyntheticEvent:
    return SyntheticEvent(event_id, [
        ChargeCloud(count, count, 0.5 + 2.0 * index, 0.5, 4.0)
        for index, count in enumerate(counts)
    ])


def four_cells() -> list[RectCell]:
    return [RectCell(chr(ord("A") + index), 2.0 * index, 2.0 * index + 1.0,
                     0.0, 1.0) for index in range(4)]


def write_response_csv(path: Path, responses: list[dict]) -> None:
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=[
            "event_id", "cell_id", "M", "region_fraction", "qbar_e",
            "enc0_e", "noise_e", "enc70_e", "qhat0", "qhat70",
        ], lineterminator="\n")
        writer.writeheader()
        for response in responses:
            for channel in response["channels"]:
                writer.writerow({
                    "event_id": response["event_id"], "cell_id": channel["cell_id"],
                    "M": response["M"], "region_fraction": response["region_fraction"],
                    "qbar_e": channel["qbar_e"], "enc0_e": channel["enc0_e"],
                    "noise_e": channel["noise_e"], "enc70_e": channel["enc70_e"],
                    "qhat0": response["qhat0"], "qhat70": response["qhat70"],
                })


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--mc-events", type=int, default=16000)
    args = parser.parse_args()
    if args.mc_events < 2000:
        raise ValueError("mc-events must be >=2000 for stable batch diagnostics")
    if args.output_dir.exists() and any(
            path.name != "test.log" for path in args.output_dir.iterdir()):
        raise RuntimeError("output-dir must be new or empty except test.log")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    audit = Audit()
    transport = make_transport()

    mapping = {
        "gas": "Ar", "pressure_bar": 1.0, "temperature_K": 293.15,
        "field_V_per_cm": 200.0, "vd_cm_per_us": 0.25,
        "CT_mm_per_sqrt_cm": 1.25, "CL_mm_per_sqrt_cm": 0.8,
        "source_id": "synthetic-test-only", "synthetic": True,
    }
    audit.check(TransportPoint.from_mapping(mapping).sigma_mm(4.0) == 2.5,
                "sigma=CT*sqrt(drift_cm)")
    audit.check(transport.sigma_mm(0.0) == 0.0, "zero drift gives point allocation")
    for field in ("CT_mm_per_sqrt_cm", "CL_mm_per_sqrt_cm", "vd_cm_per_us"):
        bad = dict(mapping)
        del bad[field]
        audit.reject(lambda bad=bad: TransportPoint.from_mapping(bad),
                     "missing transport", f"missing {field}")
    for value in (None, -1.0, float("nan"), float("inf")):
        bad = dict(mapping, CT_mm_per_sqrt_cm=value)
        audit.reject(lambda bad=bad: TransportPoint.from_mapping(bad), "",
                     f"invalid CT {value}")
    audit.reject(lambda: TransportPoint.from_mapping(dict(mapping, synthetic=False)),
                 "synthetic=True", "real/unmarked transport rejected")
    audit.reject(lambda: TransportPoint.from_mapping(dict(mapping, extra=0)),
                 "unknown transport", "unknown transport key rejected")
    audit.reject(lambda: TransportPoint.from_mapping(dict(mapping, gas="unknown")),
                 "gas", "unknown gas rejected")
    audit.reject(lambda: transport.sigma_mm(-0.1), "nonnegative", "negative drift")
    missing_path = args.output_dir / "missing-transport.json"
    missing_path.write_text(json.dumps({key: value for key, value in mapping.items()
                                       if key != "CT_mm_per_sqrt_cm"}) + "\n")
    audit.reject(lambda: TransportPoint.from_json(missing_path),
                 "missing transport", "JSON missing CT is not replaced by zero")

    cell = RectCell("rect", -1.2, 2.3, -0.7, 1.8)
    reference_cases = [
        (0.0, 0.0, 0.7), (1.0, -0.2, 1.3), (-3.0, 2.0, 0.4),
        (4.0, -4.0, 2.0), (0.2, 0.3, 0.05), (-0.4, 0.9, 5.0),
    ]
    maximum_cdf_error = 0.0
    for x, y, sigma in reference_cases:
        expected = ((ndtr((cell.xmax - x) / sigma) - ndtr((cell.xmin - x) / sigma))
                    * (ndtr((cell.ymax - y) / sigma) - ndtr((cell.ymin - y) / sigma)))
        observed = gaussian_rect_probability(x, y, sigma, cell)
        maximum_cdf_error = max(maximum_cdf_error, abs(observed - expected))
        audit.check(0.0 <= observed <= 1.0, "rectangle probability in [0,1]")
    audit.check(maximum_cdf_error <= 5e-15, "independent SciPy rectangle CDF agreement")
    audit.statistic("rectangle", "max_abs_cdf_error", maximum_cdf_error, 0.0)
    base = gaussian_rect_probability(0.3, 0.4, 0.8, cell)
    reflected = RectCell("reflected", -cell.xmax, -cell.xmin, -cell.ymax, -cell.ymin)
    audit.check(math.isclose(base, gaussian_rect_probability(-0.3, -0.4, 0.8, reflected),
                             rel_tol=0.0, abs_tol=2e-16), "rectangle reflection symmetry")
    translated = RectCell("translated", cell.xmin + 7.0, cell.xmax + 7.0,
                          cell.ymin - 3.0, cell.ymax - 3.0)
    audit.check(math.isclose(base, gaussian_rect_probability(7.3, -2.6, 0.8, translated),
                             rel_tol=0.0, abs_tol=2e-16), "rectangle translation invariance")
    scaled = RectCell("scaled", 10 * cell.xmin, 10 * cell.xmax,
                      10 * cell.ymin, 10 * cell.ymax)
    audit.check(math.isclose(base, gaussian_rect_probability(3.0, 4.0, 8.0, scaled),
                             rel_tol=0.0, abs_tol=2e-16), "rectangle scaling invariance")
    unit = RectCell("unit", 0.0, 1.0, 0.0, 1.0)
    audit.check(gaussian_rect_probability(0.0, 0.5, 0.0, unit) == 1.0,
                "sigma=0 xmin is inclusive")
    audit.check(gaussian_rect_probability(1.0, 0.5, 0.0, unit) == 0.0,
                "sigma=0 xmax is exclusive")
    audit.check(gaussian_rect_probability(0.5, 0.0, 0.0, unit) == 1.0,
                "sigma=0 ymin is inclusive")
    audit.check(gaussian_rect_probability(0.5, 1.0, 0.0, unit) == 0.0,
                "sigma=0 ymax is exclusive")
    audit.check(gaussian_rect_probability(0.5, 0.5, 1e-10, unit) == 1.0,
                "sigma approaching zero interior")
    audit.check(gaussian_rect_probability(2.0, 0.5, 1e-10, unit) == 0.0,
                "sigma approaching zero exterior")
    far_left = RectCell("far-left", -8.2, -8.1, -0.5, 0.5)
    far_right = RectCell("far-right", 8.1, 8.2, -0.5, 0.5)
    left_probability = gaussian_rect_probability(0.0, 0.0, 1.0, far_left)
    right_probability = gaussian_rect_probability(0.0, 0.0, 1.0, far_right)
    audit.check(left_probability > 0.0 and left_probability == right_probability,
                "stable far-tail CDF without catastrophic right-tail cancellation")
    audit.statistic("rectangle", "eight_sigma_tail_probability", left_probability,
                    left_probability)
    for bad_cell in (
        RectCell("bad", 0.0, 0.0, 0.0, 1.0),
        RectCell("bad", 0.0, float("nan"), 0.0, 1.0),
        RectCell("bad", 0.0, 1.0, 0.0, 1.0, readable=1),
    ):
        audit.reject(lambda bad_cell=bad_cell: bad_cell.validate(), "", "invalid cell")
    for sigma in (-1.0, float("nan"), float("inf")):
        audit.reject(lambda sigma=sigma: gaussian_rect_probability(0, 0, sigma, unit),
                     "", "invalid sigma")
    audit.reject(lambda: validate_cells([unit, RectCell("overlap", 0.5, 2, 0, 1)]),
                 "overlapping", "overlapping cells rejected")
    audit.reject(lambda: validate_cells([unit, unit]), "unique", "duplicate cell ids")
    grid = [
        RectCell("left-bottom", -1, 0, -1, 0), RectCell("right-bottom", 0, 1, -1, 0),
        RectCell("left-top", -1, 0, 0, 1), RectCell("right-top", 0, 1, 0, 1),
    ]
    probabilities, outside, closure = cloud_probabilities(
        ChargeCloud(100, 100, 0.0, 0.0, 1.0), grid, transport)
    audit.check(np.all(probabilities >= 0) and np.all(probabilities <= 1),
                "all grid probabilities in [0,1]")
    audit.check(math.isclose(math.fsum(probabilities) + outside, 1.0,
                             rel_tol=0.0, abs_tol=1e-15) and abs(closure) <= 1e-15,
                "cell plus outside probability conservation")
    audit.statistic("rectangle", "grid_outside_probability", outside, outside)

    rng = np.random.Generator(np.random.PCG64(7123))
    multinomial_p = [0.2, 0.3, 0.5]
    multinomial_n = 40
    multinomial_draws = 30000
    counts = np.array([allocate_multinomial(multinomial_n, multinomial_p, rng)
                       for _ in range(multinomial_draws)])
    audit.check(np.all(counts.sum(axis=1) == multinomial_n) and np.all(counts >= 0),
                "every multinomial draw is nonnegative and exactly conserved")
    for index, probability in enumerate(multinomial_p):
        audit.distribution("multinomial", f"category_{index}", counts[:, index],
                           multinomial_n * probability,
                           multinomial_n * probability * (1.0 - probability))
    audit.covariance("multinomial", "covariance_01", counts[:, 0], counts[:, 1],
                     -multinomial_n * 0.2 * 0.3)
    audit.covariance("multinomial", "covariance_12", counts[:, 1], counts[:, 2],
                     -multinomial_n * 0.3 * 0.5)
    zero_weight = allocate_multinomial(100, [0.0, 0.25, 0.0, 0.75], rng)
    audit.check(zero_weight.tolist() == [0, 25, 0, 75] or
                (zero_weight[0] == 0 and zero_weight[2] == 0 and zero_weight.sum() == 100),
                "zero-weight categories remain empty")
    extreme = allocate_multinomial(1000, [1e-300, 1.0, 0.0], rng)
    audit.check(extreme.tolist() == [0, 1000, 0], "extreme weights conserve without loss")
    replay_a = np.random.Generator(np.random.PCG64(91))
    replay_b = np.random.Generator(np.random.PCG64(91))
    audit.check(np.array_equal(allocate_multinomial(0, [0.2, 0.8], replay_a),
                               np.zeros(2, dtype=np.int64))
                and replay_a.random() == replay_b.random(),
                "zero-electron allocation does not consume RNG")
    merged = counts[:, 0] + counts[:, 1]
    reference_rng = np.random.Generator(np.random.PCG64(81299))
    merged_reference = np.array([
        allocate_multinomial(multinomial_n, [0.5, 0.5], reference_rng)[0]
        for _ in range(multinomial_draws)
    ])
    mean_difference_se = math.sqrt(np.var(merged, ddof=1) / multinomial_draws
                                   + np.var(merged_reference, ddof=1) / multinomial_draws)
    audit.statistic("multinomial", "merged_category_mean_difference",
                    float(np.mean(merged) - np.mean(merged_reference)), 0.0,
                    mean_difference_se)
    audit.check(abs(np.mean(merged) - np.mean(merged_reference)) <= 8 * mean_difference_se,
                "merged multinomial categories match direct two-category allocation")
    audit.distribution("multinomial", "merged_01", merged,
                       multinomial_n * 0.5, multinomial_n * 0.25)
    np.savez_compressed(args.output_dir / "multinomial-counts.npz",
                        counts=counts, merged_reference=merged_reference)
    for bad_probabilities in ([0.2, 0.3], [0.7, 0.7], [-0.1, 1.1],
                              [float("nan"), 1.0], [float("inf"), 0.0], [0.0, 0.0]):
        audit.reject(lambda bad=bad_probabilities: allocate_multinomial(1, bad, rng),
                     "", "invalid multinomial probabilities")
    audit.reject(lambda: allocate_multinomial(-1, [1.0], rng),
                 "nonnegative integer", "negative electron count")
    audit.reject(lambda: allocate_multinomial(True, [1.0], rng),
                 "nonnegative integer", "boolean electron count")

    tie_cells = [RectCell("b", 0, 1, 0, 1), RectCell("a", 2, 3, 0, 1)]
    tie_mask, tie_status = select_region([50.0, 50.0], 100, 0.5, tie_cells)
    audit.check(tie_status == "OK" and tie_mask.tolist() == [False, True],
                "equal qbar ties use cell_id ordering")
    unreadable_cells = [RectCell("read", 0, 1, 0, 1),
                        RectCell("unread", 2, 3, 0, 1, readable=False)]
    unreadable_mask, unreadable_status = select_region([50.0, 50.0], 100, 0.99,
                                                       unreadable_cells)
    audit.check(unreadable_status == "REGION_UNATTAINABLE"
                and not unreadable_mask.any(),
                "unreadable qbar cannot satisfy the full-primary target")
    audit.check(select_region([90.0], 100, 0.95, [unit])[1] == "REGION_UNATTAINABLE",
                "region denominator is primary, not surviving or in-plane charge")
    audit.reject(lambda: select_region([1.0], 100, 0.0, [unit]),
                 "(0,1]", "invalid region fraction")
    audit.reject(lambda: select_region([float("nan")], 100, 0.5, [unit]),
                 "invalid qbar", "nonfinite qbar")

    accounting_cells = [RectCell("A", 0, 1, 0, 1),
                        RectCell("B", 2, 3, 0, 1, readable=False),
                        RectCell("C", 4, 5, 0, 1)]
    accounting_event = SyntheticEvent("accounting", [
        ChargeCloud(60, 60, 0.5, 0.5, 4.0),
        ChargeCloud(50, 40, 2.5, 0.5, 4.0),
        ChargeCloud(30, 20, 20.0, 0.5, 4.0),
        ChargeCloud(40, 40, 4.5, 0.5, 4.0),
    ])
    accounting = run_response([accounting_event], accounting_cells, make_transport(ct=0),
                              0.3, 11, 12, True)["events"][0]
    audit.check(accounting["status"] == "OK" and accounting["M"] == 1,
                "point-allocation accounting region")
    audit.check(accounting["primary_total"] == 180
                and accounting["surviving_total"] == 160
                and accounting["attachment_loss"] == 20,
                "primary/surviving/attachment inputs are preserved")
    audit.check(accounting["actual_selected_e"] == 60
                and accounting["actual_unselected_readable_e"] == 40
                and accounting["actual_unreadable_e"] == 40
                and accounting["actual_outside_e"] == 20,
                "outside, unreadable and unselected-readable losses are mutually exclusive")
    audit.check(accounting["actual_conservation_error_e"] == 0
                and abs(accounting["expected_conservation_error_e"]) < 1e-12,
                "actual and expected full-primary ledgers close")
    audit.check(math.isclose(accounting["fractions_of_primary"]["actual_collection_efficiency"],
                             100 / 180), "unreadable loss is not counted twice")
    unattainable_event = SyntheticEvent("unattainable", [
        ChargeCloud(50, 50, 0.5, 0.5, 0.0),
        ChargeCloud(40, 40, 2.5, 0.5, 0.0),
        ChargeCloud(10, 10, 20.0, 0.5, 0.0),
    ])
    unattainable = run_response([unattainable_event], accounting_cells[:2], make_transport(ct=0),
                                0.99, 11, 12, True)["events"][0]
    audit.check(unattainable["status"] == "REGION_UNATTAINABLE"
                and unattainable["M"] == 0 and not any(unattainable["selected_mask"])
                and unattainable["qhat0"] is None and unattainable["qhat70"] is None,
                "unattainable region does not renormalize or enter peak statistics")
    audit.check(unattainable["expected_region_available_e"] == 50
                and unattainable["expected_unselected_readable_e"] == 50
                and unattainable["actual_conservation_error_e"] == 0,
                "unattainable event still reports available charge and closed losses")
    zero = run_response([SyntheticEvent("zero", [ChargeCloud(0, 0, 0.5, 0.5, 0.0)])],
                        [unit], make_transport(ct=0), 0.9999, 1, 2, True)["events"][0]
    audit.check(zero["status"] == "ZERO_PRIMARY" and zero["qhat0"] is None
                and zero["fractions_of_primary"]["expected_selected"] is None,
                "zero primary has undefined fractions and no peak statistic")

    sensitivity_cells = [RectCell(str(index), 2 * index, 2 * index + 1, 0, 1)
                         for index in range(5)]
    sensitivity_counts = [99600, 200, 100, 95, 5]
    sensitivity_event = point_event("sensitivity", sensitivity_counts, sensitivity_cells)
    sensitivity_m = []
    for fraction in (REGION_SENSITIVITY_FRACTIONS[0], NOMINAL_REGION_FRACTION,
                     REGION_SENSITIVITY_FRACTIONS[1]):
        response = run_response([sensitivity_event], sensitivity_cells, make_transport(ct=0),
                                fraction, 5, 6, True)["events"][0]
        audit.check(response["status"] == "OK", "sensitivity region remains attainable")
        sensitivity_m.append(response["M"])
    audit.check(sensitivity_m == [3, 4, 5],
                "99.9/99.99/99.999 percent API selects expected minimal prefixes")

    audit.check(enc_variance_fixed_m(70.0, 3) == 14700.0,
                "fixed-M analytic ENC variance")
    audit.check(enc_variance_variable_m(70.0, 2.5) == 12250.0,
                "variable-M analytic ENC variance uses E[M]")
    audit.reject(lambda: enc_variance_fixed_m(70.0, -1), "nonnegative", "negative M")
    audit.reject(lambda: enc_variance_variable_m(-70.0, 2), "nonnegative", "negative ENC")

    mc_cells = four_cells()
    mc_counts = [40, 30, 20, 10]
    events_m2 = [point_event(f"m2-{index:06d}", mc_counts, mc_cells)
                 for index in range(args.mc_events)]
    events_m1 = [point_event(f"m1-{index:06d}", mc_counts, mc_cells)
                 for index in range(args.mc_events)]
    run_m2 = run_response(events_m2, mc_cells, make_transport(ct=0),
                          0.7, 91827, 61123, True)
    run_m1 = run_response(events_m1, mc_cells, make_transport(ct=0),
                          0.4, 91827, 72229, True)
    responses_m2 = run_m2["events"]
    responses_m1 = run_m1["events"]
    audit.check(all(response["status"] == "OK" and response["M"] == 2
                    and response["qhat0"] == 70 for response in responses_m2),
                "fixed-M events select exactly two channels and qhat0=70")
    audit.check(all(len(response["channels"]) == 2 for response in responses_m2),
                "one ENC draw per selected cell/event, not per four input clouds")
    noise_m2 = np.array([response["noise_sum"] for response in responses_m2])
    noise_m1 = np.array([response["noise_sum"] for response in responses_m1])
    audit.distribution("ENC", "fixed_M2_noise_sum", noise_m2, 0.0, 2 * 70.0**2)
    noise_a = np.array([response["channels"][0]["noise_e"] for response in responses_m2])
    noise_b = np.array([response["channels"][1]["noise_e"] for response in responses_m2])
    audit.distribution("ENC", "channel_A_noise", noise_a, 0.0, 70.0**2)
    audit.distribution("ENC", "channel_B_noise", noise_b, 0.0, 70.0**2)
    audit.covariance("ENC", "channel_noise_covariance", noise_a, noise_b, 0.0)
    audit.check(all(response["qhat70"] == response["qhat0"] + response["noise_sum"]
                    for response in responses_m2), "paired qhat0/qhat70 share allocation and mask")
    negative_values = sum(channel["enc70_e"] < 0.0 for response in responses_m2
                          for channel in response["channels"])
    audit.check(negative_values > 0, "negative noisy channel charges occur and are retained")
    audit.check(all(channel["enc70_e"] == channel["enc0_e"] + channel["noise_e"]
                    for response in responses_m2 for channel in response["channels"]),
                "no negative clipping or noisy-amplitude reselection")
    audit.statistic("ENC", "negative_channel_values_retained", negative_values,
                    negative_values)
    # Interleave the equal-sized M=1/M=2 samples so every batch has E[M]=1.5.
    combined_noise = np.column_stack([noise_m1, noise_m2]).ravel()
    audit.distribution("ENC", "variable_M_noise_sum", combined_noise, 0.0, 1.5 * 70.0**2)
    audit.check(math.isclose(enc_variance_variable_m(70.0, 1.5), 1.5 * 70.0**2),
                "variable-M MC target matches E[M] formula")
    write_response_csv(args.output_dir / "sparse-responses.csv", responses_m1 + responses_m2)
    with (args.output_dir / "event-responses.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["event_id", "M", "qhat0", "qhat70", "noise_sum"])
        for response in responses_m1 + responses_m2:
            writer.writerow([response["event_id"], response["M"], response["qhat0"],
                             response["qhat70"], response["noise_sum"]])

    seed_cells = grid
    seed_events = [SyntheticEvent(f"seed-{index}", [
        ChargeCloud(5000, 5000, 0.1, -0.1, 1.5),
        ChargeCloud(3000, 3000, -0.2, 0.2, 4.0),
    ]) for index in range(2)]
    seed_run = run_response(seed_events, seed_cells, transport, 0.1, 771, 991, True)
    seed_replay = run_response(seed_events, seed_cells, transport, 0.1, 771, 991, True)
    audit.check(seed_run == seed_replay, "same seeds replay the complete response")
    reversed_run = run_response(list(reversed(seed_events)), seed_cells, transport,
                                0.1, 771, 991, True)
    reversed_by_id = {event["event_id"]: event for event in reversed_run["events"]}
    audit.check(all(event == reversed_by_id[event["event_id"]] for event in seed_run["events"]),
                "per-event streams are isolated from event list ordering")
    different_diffusion = run_response(seed_events, seed_cells, transport,
                                       0.1, 772, 991, True)["events"]
    audit.check(all(math.isclose(left["noise_sum"], right["noise_sum"])
                    and left["selected_mask"] == right["selected_mask"]
                    for left, right in zip(seed_run["events"], different_diffusion)),
                "diffusion seed does not alter the independent ENC stream or truth mask")
    audit.check(any(left["channels"] != right["channels"] or
                    left["actual_outside_e"] != right["actual_outside_e"]
                    for left, right in zip(seed_run["events"], different_diffusion)),
                "different diffusion seeds change allocated charge")
    different_enc = run_response(seed_events, seed_cells, transport,
                                 0.1, 771, 992, True)["events"]
    audit.check(all(left["selected_mask"] == right["selected_mask"]
                    and left["actual_selected_e"] == right["actual_selected_e"]
                    and left["actual_outside_e"] == right["actual_outside_e"]
                    and not math.isclose(left["noise_sum"], right["noise_sum"])
                    for left, right in zip(seed_run["events"], different_enc)),
                "ENC seed changes noise only, preserving allocation and mask")
    audit.reject(lambda: run_response(seed_events, seed_cells, transport,
                                      0.1, 771, 991, False),
                 "synthetic=True", "response requires explicit synthetic marker")
    audit.reject(lambda: run_response(seed_events, seed_cells, transport,
                                      0.1, -1, 991, True), "nonnegative", "invalid seed")

    no_fano_cells = [unit]
    no_fano_events = [SyntheticEvent(f"integer-{index}", [
        ChargeCloud(1234, 1234, 0.5, 0.5, 4.0)]) for index in range(64)]
    no_fano = run_response(no_fano_events, no_fano_cells, make_transport(ct=0),
                           1.0, 1827, 927, True)["events"]
    audit.check(all(response["qhat0"] == 1234 and response["actual_conservation_error_e"] == 0
                    for response in no_fano),
                "ENC0 preserves every input integer without a second W/Fano draw")
    low_cl = run_response(seed_events, seed_cells, make_transport(cl=0.01, vd=0.01),
                          0.1, 771, 991, True)["events"]
    high_cl = run_response(seed_events, seed_cells, make_transport(cl=999.0, vd=99.0),
                           0.1, 771, 991, True)["events"]
    audit.check(all(left["selected_mask"] == right["selected_mask"]
                    and left["channels"] == right["channels"]
                    and left["actual_outside_e"] == right["actual_outside_e"]
                    and left["expected_conservation_error_e"] ==
                    right["expected_conservation_error_e"]
                    for left, right in zip(low_cl, high_cl)),
                "CL/vd-independent infinite-time integration creates no loss")

    fields = ["category", "statistic", "observed", "expected", "standard_error", "z"]
    with (args.output_dir / "summary.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(audit.rows)
    result = {
        "schema": "s4-1-synthetic-response-validation-v1",
        "status": "PASS",
        "scope": "synthetic rectangular cells only; no real layout, real transport, Geant4 event or production",
        "checks": audit.checks,
        "statistical_samples": {
            "multinomial_draws": multinomial_draws,
            "multinomial_electrons_per_draw": multinomial_n,
            "enc_fixed_M_events": args.mc_events,
            "enc_variable_M_additional_events": args.mc_events,
            "enc_selected_channels_per_fixed_M_event": 2,
        },
        "key_results": {
            "max_rectangle_cdf_abs_error": maximum_cdf_error,
            "probability_closure_tolerance": 1e-12,
            "fixed_M": 2,
            "fixed_M_expected_ENC_variance_e2": 2 * 70.0**2,
            "fixed_M_observed_ENC_variance_e2": float(np.var(noise_m2, ddof=1)),
            "fixed_M_observed_noise_mean_e": float(np.mean(noise_m2)),
            "variable_M_expected_variance_e2": 1.5 * 70.0**2,
            "variable_M_observed_variance_e2": float(np.var(combined_noise, ddof=1)),
            "negative_noisy_channel_values_retained": negative_values,
            "sensitivity_M": sensitivity_m,
            "no_second_fano_events": len(no_fano),
            "all_ledger_actual_errors_zero": True,
        },
        "environment": {
            "python": sys.executable,
            "python_version": platform.python_version(),
            "numpy": np.__version__,
            "scipy_reference_only": scipy.__version__,
            "platform": platform.platform(),
        },
        "code_revision_at_test": subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
        "statistics": audit.rows,
        "raw_outputs": {
            "multinomial": "multinomial-counts.npz",
            "sparse_responses": "sparse-responses.csv",
            "event_responses": "event-responses.csv",
            "summary": "summary.csv",
        },
    }
    (args.output_dir / "validation.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({
        "status": "PASS", "checks": audit.checks,
        "multinomial_draws": multinomial_draws,
        "enc_events_per_M": args.mc_events,
        "fixed_M_variance": result["key_results"]["fixed_M_observed_ENC_variance_e2"],
        "variable_M_variance": result["key_results"]["variable_M_observed_variance_e2"],
        "negative_values_retained": negative_values,
        "output_dir": str(args.output_dir),
    }))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
