#!/usr/bin/env python3
"""Preliminary transverse-panel attachment and bolt-group sizing.

This script turns the calculation flow in the supplied reference image into
editable input data and repeatable calculations.

Model used
----------
Supported mass for transverse panel j:
    m_j = m_TP,j + sum(m_i,j) + sum(share_k * m_CP,k) + m_local,j

For each launch load case and axis q in {x, y, z}:
    F_q,j = SF * m_j * a_q

Equal distribution across n_a attachment stations:
    F_q,station = F_q,j / n_a

Equal distribution across n_f fasteners in a bolt group:
    F_q,bolt = F_q,station / n_f + F_q,eccentricity-per-bolt

For each bolt group, the user defines the bolt-group normal direction. It can
be a fixed global vector or a radial direction that rotates around a chosen
cylinder axis at each attachment station. The force is projected into:
    V_bolt = magnitude of the component perpendicular to the normal
    N_bolt = abs(component parallel to the normal)

The script sizes n_f against the supplied per-fastener allowables:
    shear:        V_bolt <= V_allow
    tension:      N_bolt <= N_allow
    combined:     (V_bolt/V_allow)**2 + (N_bolt/N_allow)**2 <= 1
    bearing:      V_bolt <= bearing_allowable
    pull-through: N_bolt <= pull_through_allowable

The final estimated count is the maximum of the supplied capacity checks and
the geometric minimum (normally at least two fasteners per L-bracket leg).

Important limitations
---------------------
* Equal load distribution is assumed across stations and fasteners.
* The script does not calculate bracket moments from eccentricity or bolt
  coordinates. Optional eccentricity_load_per_fastener_N_by_case values are
  added to the equal-share loads. Obtain these values from a separate,
  appropriate bracket/bolt-group analysis.
* Bearing is screened against the per-fastener shear resultant, and
  pull-through/push-through against the per-fastener normal load. These checks
  run only when the user enters corresponding allowables. The script does not
  derive allowables from material, thickness, edge distance, washer, or shell data.
* Use a consistent unit system. This script uses kg, m/s^2 (or g), and N.
* This is a preliminary calculation aid, not a certified structural design.
  Verify the applicable Reader/WP4 requirements, local load paths, combined
  load criteria, material allowables, fatigue, buckling, and detailed geometry.

Usage
-----
    python transverse_panel_bolt_sizing.py
        Uses the example input values in DEFAULT_INPUTS below.

    python transverse_panel_bolt_sizing.py my_inputs.json
        Loads a user-edited JSON input file.

    python transverse_panel_bolt_sizing.py --write-template my_inputs.json
        Writes a fresh, editable JSON template.

    python transverse_panel_bolt_sizing.py my_inputs.json --json-out results.json
        Also saves the numerical results as JSON.

No third-party packages are required.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path
from typing import Any, Optional

G0_M_S2 = 9.80665
AXES = ("x", "y", "z")


# ---------------------------------------------------------------------------
# EDITABLE EXAMPLE INPUTS
# Replace these illustrative values with your project values. Allowables are
# deliberately left as None because they must come from your design basis.
# The separate JSON template option is usually more convenient.
# ---------------------------------------------------------------------------
DEFAULT_INPUTS: dict[str, Any] = {
    "safety_factor": 1.5,
    "attachment_stations": {
        "count": 6,
        "start_angle_deg": 0.0,
    },
    "mass_model": {
        "transverse_panel_mass_kg": 0.0,
        "supported_items": [],
        "closing_panels": [
            # Example entry: {"name": "Closing panel A", "mass_kg": 0.0, "share": 0.5}
        ],
        "local_attachment_hardware_mass_kg": 0.0,
    },
    "load_cases": [
        {
            "name": "Example load case",
            "acceleration_unit": "g",  # "g" or "m/s2"
            "acceleration": {"x": 0.0, "y": 0.0, "z": 0.0},
        }
    ],
    "bolt_groups": {
        "panel_side": {
            "normal_direction": {"mode": "fixed", "vector": {"x": 0.0, "y": 0.0, "z": 1.0}},
            "fasteners_per_attachment": 2,
            "minimum_fasteners": 2,
            "shear_allowable_N": None,
            "tension_allowable_N": None,
            "bearing_allowable_N": None,
            "pull_through_allowable_N": None,
            "eccentricity_load_per_fastener_N_by_case": {},
        },
        "shell_side": {
            "normal_direction": {"mode": "radial", "cylinder_axis": "z", "zero_angle_deg": 0.0},
            "fasteners_per_attachment": 2,
            "minimum_fasteners": 2,
            "shear_allowable_N": None,
            "tension_allowable_N": None,
            "bearing_allowable_N": None,
            "pull_through_allowable_N": None,
            "eccentricity_load_per_fastener_N_by_case": {},
        },
    },
    "max_fasteners_to_search": 10000,
}


def _number(value: Any, label: str, *, minimum: Optional[float] = None) -> float:
    """Convert a value to float and validate it."""
    if isinstance(value, bool):
        raise ValueError(f"{label} must be a number, not a boolean.")
    try:
        result = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{label} must be a numeric value; received {value!r}.") from exc
    if not math.isfinite(result):
        raise ValueError(f"{label} must be finite.")
    if minimum is not None and result < minimum:
        raise ValueError(f"{label} must be >= {minimum}.")
    return result


def _positive_int(value: Any, label: str, *, minimum: int = 1) -> int:
    number = _number(value, label, minimum=minimum)
    if not number.is_integer():
        raise ValueError(f"{label} must be an integer.")
    return int(number)


def _optional_allowable(value: Any, label: str) -> Optional[float]:
    if value is None or value == "":
        return None
    return _number(value, label, minimum=1e-12)


def _vec3(mapping: Any, label: str) -> dict[str, float]:
    if mapping is None:
        mapping = {}
    if not isinstance(mapping, dict):
        raise ValueError(f"{label} must be an object with x, y, and z values.")
    return {axis: _number(mapping.get(axis, 0.0), f"{label}.{axis}") for axis in AXES}


def calculate_supported_mass(mass_model: dict[str, Any]) -> dict[str, Any]:
    """Calculate panel supported mass, preserving the mass breakdown."""
    panel_mass = _number(
        mass_model.get("transverse_panel_mass_kg"),
        "mass_model.transverse_panel_mass_kg",
        minimum=0.0,
    )
    local_hardware = _number(
        mass_model.get("local_attachment_hardware_mass_kg", 0.0),
        "mass_model.local_attachment_hardware_mass_kg",
        minimum=0.0,
    )

    items = mass_model.get("supported_items", [])
    if not isinstance(items, list):
        raise ValueError("mass_model.supported_items must be a list.")
    item_rows = []
    for index, item in enumerate(items, start=1):
        if not isinstance(item, dict):
            raise ValueError(f"supported_items entry {index} must be an object.")
        name = str(item.get("name", f"Supported item {index}"))
        mass = _number(item.get("mass_kg"), f"{name}.mass_kg", minimum=0.0)
        item_rows.append({"name": name, "mass_kg": mass})

    closing_panels = mass_model.get("closing_panels", [])
    if not isinstance(closing_panels, list):
        raise ValueError("mass_model.closing_panels must be a list.")
    closing_rows = []
    for index, panel in enumerate(closing_panels, start=1):
        if not isinstance(panel, dict):
            raise ValueError(f"closing_panels entry {index} must be an object.")
        name = str(panel.get("name", f"Closing panel {index}"))
        mass = _number(panel.get("mass_kg"), f"{name}.mass_kg", minimum=0.0)
        share = _number(panel.get("share", 0.5), f"{name}.share", minimum=0.0)
        if share > 1.0:
            raise ValueError(f"{name}.share must be between 0 and 1.")
        contribution = mass * share
        closing_rows.append(
            {"name": name, "mass_kg": mass, "share": share, "contribution_kg": contribution}
        )

    items_total = sum(row["mass_kg"] for row in item_rows)
    closing_total = sum(row["contribution_kg"] for row in closing_rows)
    total = panel_mass + items_total + closing_total + local_hardware

    return {
        "transverse_panel_mass_kg": panel_mass,
        "supported_items": item_rows,
        "supported_items_total_kg": items_total,
        "closing_panels": closing_rows,
        "closing_panel_contribution_total_kg": closing_total,
        "local_attachment_hardware_mass_kg": local_hardware,
        "supported_mass_kg": total,
    }


def _normalise_load_cases(raw_cases: Any) -> list[dict[str, Any]]:
    if not isinstance(raw_cases, list) or not raw_cases:
        raise ValueError("load_cases must be a non-empty list.")
    cases = []
    for index, case in enumerate(raw_cases, start=1):
        if not isinstance(case, dict):
            raise ValueError(f"load_cases entry {index} must be an object.")
        name = str(case.get("name", f"Load case {index}"))
        unit = str(case.get("acceleration_unit", "g")).strip().lower()
        if unit in {"m/s^2", "m/s2", "mps2"}:
            unit = "m/s2"
            factor = 1.0
        elif unit in {"g", "gee"}:
            unit = "g"
            factor = G0_M_S2
        else:
            raise ValueError(
                f"{name}: acceleration_unit must be 'g' or 'm/s2', not {unit!r}."
            )
        acceleration_input = _vec3(case.get("acceleration", {}), f"{name}.acceleration")
        acceleration_si = {axis: acceleration_input[axis] * factor for axis in AXES}
        cases.append(
            {
                "name": name,
                "acceleration_unit": unit,
                "acceleration_input": acceleration_input,
                "acceleration_m_s2": acceleration_si,
            }
        )
    return cases


def _eccentricity_vector(group: dict[str, Any], case_name: str) -> dict[str, float]:
    """Return optional additional per-fastener loads from a separate moment analysis."""
    by_case = group.get("eccentricity_load_per_fastener_N_by_case", {}) or {}
    if not isinstance(by_case, dict):
        raise ValueError(
            "eccentricity_load_per_fastener_N_by_case must be an object keyed by load-case name."
        )
    return _vec3(by_case.get(case_name, {}), f"{case_name}.eccentricity_load_per_fastener_N")


def _normal_vector_for_station(group: dict[str, Any], station_angle_deg: float) -> dict[str, float]:
    """Resolve a bolt-group normal vector for one station.

    Supported forms:
      {"mode": "fixed", "vector": {"x": 0, "y": 0, "z": 1}}
      {"mode": "radial", "cylinder_axis": "z", "zero_angle_deg": 0}

    For backwards compatibility, {"normal_axis": "x"|"y"|"z"} is also accepted.
    Radial mode defines angle 0 along the first listed transverse basis direction:
      cylinder z -> +x at 0 deg, then +y
      cylinder y -> +x at 0 deg, then +z
      cylinder x -> +y at 0 deg, then +z
    """
    spec = group.get("normal_direction")
    if spec is None:
        axis = str(group.get("normal_axis", "z")).lower()
        if axis not in AXES:
            raise ValueError("normal_axis must be x, y, or z.")
        return {a: 1.0 if a == axis else 0.0 for a in AXES}

    if not isinstance(spec, dict):
        raise ValueError("normal_direction must be an object.")
    mode = str(spec.get("mode", "fixed")).lower()
    if mode == "fixed":
        vector = _vec3(spec.get("vector", {}), "normal_direction.vector")
        magnitude = math.sqrt(sum(vector[a] ** 2 for a in AXES))
        if magnitude <= 1e-12:
            raise ValueError("normal_direction.vector must not be a zero vector.")
        return {a: vector[a] / magnitude for a in AXES}

    if mode == "radial":
        cylinder_axis = str(spec.get("cylinder_axis", "z")).lower()
        if cylinder_axis not in AXES:
            raise ValueError("normal_direction.cylinder_axis must be x, y, or z.")
        zero_angle = _number(spec.get("zero_angle_deg", 0.0), "normal_direction.zero_angle_deg")
        rotation_sign = _number(spec.get("rotation_sign", 1.0), "normal_direction.rotation_sign")
        if rotation_sign not in (-1.0, 1.0):
            raise ValueError("normal_direction.rotation_sign must be either 1 or -1.")
        angle = math.radians((station_angle_deg + zero_angle) * rotation_sign)
        c, sn = math.cos(angle), math.sin(angle)
        if cylinder_axis == "z":
            return {"x": c, "y": sn, "z": 0.0}
        if cylinder_axis == "y":
            return {"x": c, "y": 0.0, "z": sn}
        return {"x": 0.0, "y": c, "z": sn}

    raise ValueError("normal_direction.mode must be 'fixed' or 'radial'.")


def _bolt_load_for_count(
    force_per_attachment_N: dict[str, float],
    eccentricity_per_fastener_N: dict[str, float],
    normal_vector: dict[str, float],
    fastener_count: int,
) -> dict[str, Any]:
    """Resolve one representative fastener's force into shear and normal parts."""
    per_bolt = {
        axis: force_per_attachment_N[axis] / fastener_count + eccentricity_per_fastener_N[axis]
        for axis in AXES
    }
    normal_signed = sum(per_bolt[axis] * normal_vector[axis] for axis in AXES)
    shear_components = {
        axis: per_bolt[axis] - normal_signed * normal_vector[axis]
        for axis in AXES
    }
    shear = math.sqrt(sum(shear_components[axis] ** 2 for axis in AXES))
    normal = abs(normal_signed)
    return {
        "components_N": per_bolt,
        "normal_direction_vector": normal_vector,
        "shear_components_global_N": shear_components,
        "shear_resultant_N": shear,
        "normal_signed_N": normal_signed,
        "normal_magnitude_N": normal,
    }


def _find_min_count(
    force_per_attachment_N: dict[str, float],
    eccentricity_per_fastener_N: dict[str, float],
    normal_vector: dict[str, float],
    max_count: int,
    criterion: str,
    shear_allowable_N: Optional[float] = None,
    tension_allowable_N: Optional[float] = None,
) -> Optional[int]:
    """Find the smallest count satisfying a single or combined allowable check."""
    if criterion in {"shear", "bearing"} and shear_allowable_N is None:
        return None
    if criterion in {"tension", "pull_through"} and tension_allowable_N is None:
        return None
    if criterion == "combined" and (shear_allowable_N is None or tension_allowable_N is None):
        return None

    for count in range(1, max_count + 1):
        loads = _bolt_load_for_count(
            force_per_attachment_N, eccentricity_per_fastener_N, normal_vector, count
        )
        shear = loads["shear_resultant_N"]
        normal = loads["normal_magnitude_N"]
        if criterion == "shear":
            passes = shear <= float(shear_allowable_N)
        elif criterion == "tension":
            passes = normal <= float(tension_allowable_N)
        elif criterion == "combined":
            interaction = (shear / float(shear_allowable_N)) ** 2 + (
                normal / float(tension_allowable_N)
            ) ** 2
            passes = interaction <= 1.0 + 1e-12
        elif criterion == "bearing":
            passes = shear <= float(shear_allowable_N)
        elif criterion == "pull_through":
            passes = normal <= float(tension_allowable_N)
        else:
            raise ValueError(f"Unknown sizing criterion: {criterion}")
        if passes:
            return count
    return None


def analyse_bolt_group(
    group_name: str,
    group: dict[str, Any],
    load_case_results: list[dict[str, Any]],
    station_positions: list[dict[str, float]],
    max_count: int,
) -> dict[str, Any]:
    """Check actual bolt count and estimate a required count for one bolt group."""
    actual_count = _positive_int(
        group.get("fasteners_per_attachment"),
        f"bolt_groups.{group_name}.fasteners_per_attachment",
    )
    minimum_count = _positive_int(
        group.get("minimum_fasteners", 2),
        f"bolt_groups.{group_name}.minimum_fasteners",
    )
    allowables = {
        "shear_allowable_N": _optional_allowable(
            group.get("shear_allowable_N"), f"{group_name}.shear_allowable_N"
        ),
        "tension_allowable_N": _optional_allowable(
            group.get("tension_allowable_N"), f"{group_name}.tension_allowable_N"
        ),
        "bearing_allowable_N": _optional_allowable(
            group.get("bearing_allowable_N"), f"{group_name}.bearing_allowable_N"
        ),
        "pull_through_allowable_N": _optional_allowable(
            group.get("pull_through_allowable_N"), f"{group_name}.pull_through_allowable_N"
        ),
    }

    required_by_check: dict[str, list[int]] = {
        "shear": [],
        "tension": [],
        "combined_bolt": [],
        "bearing": [],
        "pull_through": [],
    }
    unsatisfied_within_search: set[str] = set()
    case_rows = []

    for case in load_case_results:
        name = case["name"]
        eccentricity = _eccentricity_vector(group, name)
        force_per_attachment = case["force_per_attachment_N"]
        station_results = []

        for station in station_positions:
            station_number = station["station_number"]
            angle = station["angle_deg"]
            normal_vector = _normal_vector_for_station(group, angle)
            actual = _bolt_load_for_count(
                force_per_attachment, eccentricity, normal_vector, actual_count
            )
            shear = actual["shear_resultant_N"]
            normal = actual["normal_magnitude_N"]

            interaction = None
            if allowables["shear_allowable_N"] and allowables["tension_allowable_N"]:
                interaction = (
                    shear / allowables["shear_allowable_N"]
                ) ** 2 + (normal / allowables["tension_allowable_N"]) ** 2

            checks = {
                "shear": _check_ratio(shear, allowables["shear_allowable_N"]),
                "tension": _check_ratio(normal, allowables["tension_allowable_N"]),
                "bearing": _check_ratio(shear, allowables["bearing_allowable_N"]),
                "pull_through": _check_ratio(normal, allowables["pull_through_allowable_N"]),
                "combined_interaction": {
                    "value": interaction,
                    "limit": 1.0 if interaction is not None else None,
                    "pass": (interaction <= 1.0 + 1e-12) if interaction is not None else None,
                },
            }

            criteria = {
                "shear": ("shear", allowables["shear_allowable_N"], None),
                "tension": ("tension", None, allowables["tension_allowable_N"]),
                "combined_bolt": (
                    "combined",
                    allowables["shear_allowable_N"],
                    allowables["tension_allowable_N"],
                ),
                "bearing": ("bearing", allowables["bearing_allowable_N"], None),
                "pull_through": ("pull_through", None, allowables["pull_through_allowable_N"]),
            }
            station_min_counts: dict[str, Optional[int]] = {}
            for key, (criterion, shear_cap, tension_cap) in criteria.items():
                count = _find_min_count(
                    force_per_attachment,
                    eccentricity,
                    normal_vector,
                    max_count,
                    criterion,
                    shear_allowable_N=shear_cap,
                    tension_allowable_N=tension_cap,
                )
                station_min_counts[key] = count
                if count is not None:
                    required_by_check[key].append(count)
                elif (shear_cap is not None) or (tension_cap is not None):
                    unsatisfied_within_search.add(key)

            station_results.append(
                {
                    "station_number": station_number,
                    "angle_deg": angle,
                    "normal_direction_vector": normal_vector,
                    "actual_fastener_load": actual,
                    "checks_at_entered_fastener_count": checks,
                    "minimum_fastener_counts": station_min_counts,
                }
            )

        case_rows.append(
            {
                "name": name,
                "eccentricity_load_per_fastener_N": eccentricity,
                "stations": station_results,
            }
        )

    # Use the combined shear/tension bolt interaction where both allowables
    # exist. Bearing and pull-through remain additional independent checks.
    if required_by_check["combined_bolt"]:
        bolt_count = max(required_by_check["combined_bolt"])
        bolt_count_basis = "combined shear/tension interaction"
    else:
        single_mode = required_by_check["shear"] + required_by_check["tension"]
        bolt_count = max(single_mode) if single_mode else None
        bolt_count_basis = "available single-mode bolt check" if single_mode else None

    bearing_count = max(required_by_check["bearing"]) if required_by_check["bearing"] else None
    pull_count = max(required_by_check["pull_through"]) if required_by_check["pull_through"] else None

    supplied_capacity_checks = [
        value for value in (
            allowables["shear_allowable_N"],
            allowables["tension_allowable_N"],
            allowables["bearing_allowable_N"],
            allowables["pull_through_allowable_N"],
        ) if value is not None
    ]
    if unsatisfied_within_search:
        required_total = None
        failed_names = ", ".join(sorted(unsatisfied_within_search))
        sizing_status = (
            f"no passing count found up to max_fasteners_to_search={max_count} "
            f"for: {failed_names}; increase the search limit or review the entered inputs"
        )
    elif supplied_capacity_checks:
        required_candidates = [minimum_count]
        if bolt_count is not None:
            required_candidates.append(bolt_count)
        if bearing_count is not None:
            required_candidates.append(bearing_count)
        if pull_count is not None:
            required_candidates.append(pull_count)
        required_total = max(required_candidates)
        sizing_status = "based on entered allowables only; omitted checks still require assessment"
    else:
        required_total = None
        sizing_status = "not sized: enter bolt, bearing, and/or pull-through allowables"

    orientation = group.get("normal_direction", {})
    if orientation:
        orientation_mode = str(orientation.get("mode", "fixed")).lower()
        if orientation_mode == "radial":
            orientation_description = (
                f"radial about {str(orientation.get('cylinder_axis', 'z')).upper()} axis"
            )
        else:
            orientation_description = "fixed normal vector"
    else:
        orientation_description = f"fixed axis {str(group.get('normal_axis', 'z')).upper()}"

    return {
        "bolt_group": group_name,
        "orientation_description": orientation_description,
        "fasteners_per_attachment_entered": actual_count,
        "minimum_fasteners_per_attachment": minimum_count,
        "allowables_N_per_fastener": allowables,
        "load_cases": case_rows,
        "required_count_by_check": {
            "bolt_shear": max(required_by_check["shear"]) if required_by_check["shear"] else None,
            "bolt_tension": max(required_by_check["tension"]) if required_by_check["tension"] else None,
            "combined_bolt": bolt_count,
            "bearing": bearing_count,
            "pull_through": pull_count,
        },
        "bolt_count_basis": bolt_count_basis,
        "estimated_required_fasteners_per_attachment": required_total,
        "entered_count_meets_estimated_count": (
            actual_count >= required_total if required_total is not None else None
        ),
        "sizing_status": sizing_status,
    }


def _check_ratio(demand: float, allowable: Optional[float]) -> dict[str, Any]:
    if allowable is None:
        return {"demand_N": demand, "allowable_N": None, "utilization": None, "pass": None}
    utilization = demand / allowable
    return {
        "demand_N": demand,
        "allowable_N": allowable,
        "utilization": utilization,
        "pass": utilization <= 1.0 + 1e-12,
    }


def run_analysis(inputs: dict[str, Any]) -> dict[str, Any]:
    """Run the supported-mass, inertial-load, station-sharing, and bolt checks."""
    if not isinstance(inputs, dict):
        raise ValueError("The input configuration must be a JSON object.")

    safety_factor = _number(inputs.get("safety_factor"), "safety_factor", minimum=1e-12)
    station_data = inputs.get("attachment_stations", {})
    if not isinstance(station_data, dict):
        raise ValueError("attachment_stations must be an object.")
    station_count = _positive_int(station_data.get("count"), "attachment_stations.count")
    start_angle = _number(station_data.get("start_angle_deg", 0.0), "start_angle_deg")
    angular_spacing = 360.0 / station_count

    mass = calculate_supported_mass(inputs.get("mass_model", {}))
    cases = _normalise_load_cases(inputs.get("load_cases"))
    max_count = _positive_int(
        inputs.get("max_fasteners_to_search", 10000), "max_fasteners_to_search"
    )

    load_case_results = []
    for case in cases:
        total_force = {
            axis: safety_factor * mass["supported_mass_kg"] * case["acceleration_m_s2"][axis]
            for axis in AXES
        }
        per_attachment = {axis: total_force[axis] / station_count for axis in AXES}
        load_case_results.append(
            {
                "name": case["name"],
                "acceleration_unit": case["acceleration_unit"],
                "acceleration_input": case["acceleration_input"],
                "acceleration_m_s2": case["acceleration_m_s2"],
                "total_panel_force_N": total_force,
                "force_per_attachment_N": per_attachment,
            }
        )

    # All stations receive the same global resultant in the equal-distribution
    # model; local bolt-group normal directions may rotate with station angle.
    station_positions = []
    station_rows = []
    for station_index in range(station_count):
        angle = (start_angle + station_index * angular_spacing) % 360.0
        station = {"station_number": station_index + 1, "angle_deg": angle}
        station_positions.append(station)
        station_rows.append(
            {
                **station,
                "load_cases": [
                    {"name": case["name"], "force_N": case["force_per_attachment_N"]}
                    for case in load_case_results
                ],
            }
        )

    groups = inputs.get("bolt_groups", {})
    if not isinstance(groups, dict) or not groups:
        raise ValueError("bolt_groups must contain at least one bolt-group configuration.")
    group_results = []
    for group_name, group in groups.items():
        if not isinstance(group, dict):
            raise ValueError(f"bolt_groups.{group_name} must be an object.")
        group_results.append(
            analyse_bolt_group(group_name, group, load_case_results, station_positions, max_count)
        )

    return {
        "safety_factor": safety_factor,
        "attachment_stations": {
            "count": station_count,
            "angular_spacing_deg": angular_spacing,
            "start_angle_deg": start_angle,
        },
        "mass_breakdown": mass,
        "load_cases": load_case_results,
        "station_distribution": station_rows,
        "bolt_groups": group_results,
        "assumptions_and_limits": [
            "Equal distribution across attachment stations.",
            "Equal distribution across fasteners in each bolt group, plus any entered per-fastener eccentricity load.",
            "Bolt-group normal direction is user-defined as a fixed vector or radial direction around a cylinder axis.",
            "Bearing and pull-through allowables are user inputs and are not calculated by this script.",
            "Moment-induced loads are not derived from geometry; enter them from a separate bolt-group analysis.",
            "A required fastener count is only as complete as the allowables supplied in the input file.",
        ],
    }


def _fmt(value: Optional[float], digits: int = 3) -> str:
    if value is None:
        return "not entered"
    return f"{value:,.{digits}f}"


def print_report(results: dict[str, Any]) -> None:
    """Print a human-readable report to the terminal."""
    stations = results["attachment_stations"]
    mass = results["mass_breakdown"]
    print("\nTRANSVERSE PANEL ATTACHMENT / BOLT-GROUP PRELIMINARY SIZING")
    print("=" * 68)
    print(f"Safety factor:                     {results['safety_factor']:g}")
    print(f"Attachment stations:               {stations['count']}")
    print(f"Angular spacing:                   {stations['angular_spacing_deg']:.3f} deg")
    print(f"Supported mass per panel:          {mass['supported_mass_kg']:.3f} kg")
    print("\nMASS BREAKDOWN")
    print("-" * 68)
    print(f"Transverse panel:                  {mass['transverse_panel_mass_kg']:.3f} kg")
    for item in mass["supported_items"]:
        print(f"Supported item — {item['name']}: {item['mass_kg']:.3f} kg")
    for panel in mass["closing_panels"]:
        print(
            f"Closing panel — {panel['name']}: {panel['mass_kg']:.3f} kg "
            f"x share {panel['share']:.3f} = {panel['contribution_kg']:.3f} kg"
        )
    print(
        "Local attachment hardware:         "
        f"{mass['local_attachment_hardware_mass_kg']:.3f} kg"
    )

    print("\nINERTIAL LOADS AND LOAD PER ATTACHMENT")
    print("-" * 68)
    for case in results["load_cases"]:
        print(f"\nLoad case: {case['name']}")
        print(
            "  Acceleration input: "
            f"x={case['acceleration_input']['x']:g}, "
            f"y={case['acceleration_input']['y']:g}, "
            f"z={case['acceleration_input']['z']:g} {case['acceleration_unit']}"
        )
        total = case["total_panel_force_N"]
        one = case["force_per_attachment_N"]
        print(
            f"  Total panel force:      Fx={total['x']:,.2f} N, "
            f"Fy={total['y']:,.2f} N, Fz={total['z']:,.2f} N"
        )
        print(
            f"  Per attachment station: Fx={one['x']:,.2f} N, "
            f"Fy={one['y']:,.2f} N, Fz={one['z']:,.2f} N"
        )

    print("\nATTACHMENT STATIONS")
    print("-" * 68)
    print("Station | Angle (deg)")
    for station in results["station_distribution"]:
        print(f"{station['station_number']:>7} | {station['angle_deg']:>10.3f}")

    for group in results["bolt_groups"]:
        print("\n" + "=" * 68)
        print(f"BOLT GROUP: {group['bolt_group']}")
        print("-" * 68)
        print(f"Orientation mode:                   {group['orientation_description']}")
        print(f"Fasteners entered per attachment:   {group['fasteners_per_attachment_entered']}")
        print(f"Geometric minimum:                  {group['minimum_fasteners_per_attachment']}")
        for case in group["load_cases"]:
            print(f"\n  Load case: {case['name']}")
            for station in case["stations"]:
                actual = station["actual_fastener_load"]
                checks = station["checks_at_entered_fastener_count"]
                comps = actual["components_N"]
                nvec = station["normal_direction_vector"]
                print(
                    f"    Station {station['station_number']} at {station['angle_deg']:.1f} deg "
                    f"(normal=[{nvec['x']:.3f}, {nvec['y']:.3f}, {nvec['z']:.3f}]):"
                )
                print(
                    f"      Per-fastener components: Fx={comps['x']:,.2f} N, "
                    f"Fy={comps['y']:,.2f} N, Fz={comps['z']:,.2f} N"
                )
                print(f"      Shear resultant V:     {actual['shear_resultant_N']:,.2f} N")
                print(f"      Normal load |N|:        {actual['normal_magnitude_N']:,.2f} N")
                print("      Checks at entered fastener count:")
                for label in ("shear", "tension", "combined_interaction", "bearing", "pull_through"):
                    check = checks[label]
                    if label == "combined_interaction":
                        if check["value"] is None:
                            print("        Combined interaction: not checked (enter shear and tension allowables)")
                        else:
                            status = "PASS" if check["pass"] else "FAIL"
                            print(f"        Combined interaction: {check['value']:.4f} / 1.0000 — {status}")
                    else:
                        if check["utilization"] is None:
                            print(f"        {label.replace('_', ' ').title()}: not checked (allowable not entered)")
                        else:
                            status = "PASS" if check["pass"] else "FAIL"
                            print(
                                f"        {label.replace('_', ' ').title()}: "
                                f"{check['demand_N']:,.2f} / {check['allowable_N']:,.2f} N "
                                f"(util. {check['utilization']:.3f}) — {status}"
                            )

        print("\n  Minimum fasteners per attachment (envelope of all stations/load cases):")
        for label, value in group["required_count_by_check"].items():
            print(f"    {label.replace('_', ' ').title():<22} {value if value is not None else 'not calculated'}")
        required = group["estimated_required_fasteners_per_attachment"]
        print(
            "  ESTIMATED REQUIRED FASTENERS:     "
            f"{required if required is not None else 'not calculated'}"
        )
        if required is not None:
            status = "MEETS ESTIMATE" if group["entered_count_meets_estimated_count"] else "BELOW ESTIMATE"
            print(f"  Entered fastener count status:    {status}")
        print(f"  Sizing note: {group['sizing_status']}")

    print("\nNOTES")
    print("-" * 68)
    for note in results["assumptions_and_limits"]:
        print(f"* {note}")
    print("\nUse the results as a preliminary load-distribution calculation only.")


def write_template(path: Path) -> None:
    path.write_text(json.dumps(DEFAULT_INPUTS, indent=4) + "\n", encoding="utf-8")


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description="Calculate transverse-panel attachment loads and preliminary bolt counts."
    )
    parser.add_argument(
        "input_json",
        nargs="?",
        help="Path to a JSON input file. Uses DEFAULT_INPUTS when omitted.",
    )
    parser.add_argument(
        "--write-template",
        metavar="PATH",
        help="Write an editable JSON input template to PATH, then exit.",
    )
    parser.add_argument(
        "--json-out",
        metavar="PATH",
        help="Also write the full numerical results to this JSON file.",
    )
    args = parser.parse_args(argv)

    if args.write_template:
        path = Path(args.write_template)
        write_template(path)
        print(f"Wrote editable input template: {path}")
        return 0

    try:
        if args.input_json:
            input_path = Path(args.input_json)
            inputs = json.loads(input_path.read_text(encoding="utf-8"))
        else:
            inputs = DEFAULT_INPUTS
        results = run_analysis(inputs)
        print_report(results)
        if args.json_out:
            output_path = Path(args.json_out)
            output_path.write_text(json.dumps(results, indent=4) + "\n", encoding="utf-8")
            print(f"\nFull results saved to: {output_path}")
        return 0
    except (OSError, json.JSONDecodeError, ValueError, KeyError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
