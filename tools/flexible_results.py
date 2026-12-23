"""Numbers, charts and the drop view for the flexible-rotor studies (Parts 2 and 3) of the rotor
page.
"""

import math
import sys
from types import SimpleNamespace

import numpy as np

SHOWN_FRICTIONS = (0.05, 0.2, 0.3)


def rounded(values, digits):
    return [None if not math.isfinite(v) else round(float(v), digits) for v in np.ravel(values)]


def decibels(ratio):
    return 20 * np.log10(ratio)


def grouped(value):
    return f"{value:,.0f}"


def micrometres_per_amp(magnitude):
    return 1e6 * np.asarray(magnitude)


def load_flexible_results(load):
    flexible, parameters = load("flexible")
    cancel, _ = load("cancel")
    drop, _ = load("drop")
    identify, _ = load("identify")
    zone_a = 9.5
    if flexible.radius.max() >= 1 or decibels(flexible.peakSensitivity.max()) >= zone_a:
        sys.exit("the new controller leaves zone A; update the text")
    if flexible.pidRadius.min() <= 1:
        sys.exit("the PID now holds the flexible rotor at some speed; update the text")
    if (
        not np.all(drop.lifted)
        or identify.before.radius <= 1
        or identify.before.radiusAtRest >= 1
        or (identify.after.radius >= 1)
    ):
        sys.exit("a drop or identification claim no longer holds; update the text")
    bending = flexible.frequency_Hz[2:]
    friction = np.asarray(drop.friction)
    factor = np.asarray(identify.modulusFactor)
    radius = np.asarray(identify.modulusRadius)
    peaks = decibels(np.asarray(identify.modulusPeak))
    if (
        max(
            abs(identify.foundBending_Hz[0] / identify.actualBending_Hz[0] - 1),
            np.max(np.abs(np.asarray(identify.found) / np.asarray(identify.actual) - 1)),
        )
        > 0.01
    ):
        sys.exit("the identification is no longer within 1%; update the text")
    return SimpleNamespace(
        flexible=flexible,
        parameters=parameters,
        cancel=cancel,
        drop=drop,
        identify=identify,
        zone_a=zone_a,
        bending=bending,
        friction=friction,
        factor=factor,
        radius=radius,
        peaks=peaks,
    )


def bending_shapes_chart(results):
    z = 1000 * np.asarray(results.flexible.nodeZ)
    shape = np.asarray(results.flexible.nodeShape)
    return {
        "type": "line",
        "x": rounded(z, 0),
        "xLabel": "Position along the shaft, mm",
        "yLabel": "Bending",
        "digits": 2,
        "xDigits": 0,
        "series": [
            {
                "name": f"First shape, {results.bending[0]:.0f} Hz",
                "y": rounded(shape[:, 2] / np.abs(shape[:, 2]).max(), 3),
            },
            {
                "name": f"Second shape, {results.bending[1]:.0f} Hz",
                "y": rounded(shape[:, 3] / np.abs(shape[:, 3]).max(), 3),
            },
        ],
        "events": [
            {"x": round(1000 * float(b)), "label": f"Bearing {name}"}
            for b, name in zip(results.parameters.bearing.position_m, "AB")
        ],
        "height": 260,
    }


def flex_sensitivity_chart(results):
    rpm = np.asarray(results.flexible.rpm)
    return {
        "type": "line",
        "x": rounded(rpm, 0),
        "xLabel": "Spin speed, rpm",
        "yLabel": "Closeness to losing control, dB",
        "digits": 2,
        "xDigits": 0,
        "series": [
            {
                "name": "New controller on the flexible rotor",
                "y": rounded(decibels(np.asarray(results.flexible.peakSensitivity)), 3),
            }
        ],
        "references": [
            {"y": 9.54, "label": "Limit for new machines, 9.5 dB"},
            {"y": 12.04, "label": "Limit for used machines, 12 dB"},
        ],
        "yRange": [0, 14],
        "yTicks": [0, 4, 8, 12],
        "height": 240,
    }


def cancel_force_chart(results):
    cancel_rpm = np.asarray(results.cancel.rpm)
    return {
        "type": "line",
        "x": rounded(cancel_rpm, 0),
        "xLabel": "Spin speed, rpm",
        "yLabel": "Shaking force on the bearings, N",
        "digits": 1,
        "xDigits": 0,
        "series": [
            {"name": "Without learning", "y": rounded(np.asarray(results.cancel.force_N)[:, 0], 2)},
            {
                "name": "After learning the wobble",
                "y": rounded(np.asarray(results.cancel.force_N)[:, 1], 2),
            },
        ],
        "height": 260,
    }


def drop_table_table(results):
    return {
        "type": "table",
        "columns": [
            "Friction in the backup bearings",
            "Largest contact force",
            "What the shaft does",
            "After the power returns",
        ],
        "rows": [
            [
                f"{f:g}",
                "Not meaningful" if hit else f"{force:.0f} N",
                "Whirls backward into the magnets" if hit else "Bounces and settles at the bottom",
                "Lost" if hit else f"Off the bearing in {1000 * t:.1f} ms",
            ]
            for f, force, hit, t in zip(
                results.friction,
                results.drop.peakContact_N,
                np.asarray(results.drop.reachedMagnets, dtype=bool),
                results.drop.contactAfterPower_s,
            )
        ],
    }


def identified_chart(results):
    curve = np.asarray(results.identify.curveAt_Hz)
    return {
        "type": "line",
        "logX": True,
        "logY": True,
        "x": rounded(curve, 1),
        "xLabel": "Frequency, Hz",
        "yLabel": "Motion for each amp, µm",
        "digits": 2,
        "xDigits": 0,
        "series": [
            {
                "name": "Shaft as designed",
                "y": [float(f"{v:.4g}") for v in micrometres_per_amp(results.identify.modelCurve)],
            },
            {
                "name": "Shaft worked out from the measurement",
                "y": [float(f"{v:.4g}") for v in micrometres_per_amp(results.identify.fittedCurve)],
            },
            {
                "name": "Measured",
                "y": [
                    float(f"{v:.4g}")
                    for v in np.interp(
                        np.log(curve),
                        np.log(results.identify.measuredAt_Hz),
                        micrometres_per_amp(results.identify.measured),
                    )
                ],
            },
        ],
        "xTicks": [20, 50, 100, 200, 500, 1000],
        "height": 290,
    }


def tolerance_chart(results):
    return {
        "type": "line",
        "markers": True,
        "x": rounded(results.factor, 2),
        "xLabel": "Stiffness of the shaft, 1 means as designed",
        "yLabel": "Closeness to losing control, dB",
        "digits": 1,
        "xDigits": 2,
        "series": [
            {"name": "Stable", "y": rounded(np.where(results.radius < 1, results.peaks, np.nan), 2)}
        ],
        "references": [{"y": 9.54, "label": "Limit for new machines, 9.5 dB"}],
        "height": 240,
    }


def flexible_numbers_for_text(results):
    top = -1
    survived = results.friction[~np.asarray(results.drop.reachedMagnets, dtype=bool)]
    lost = results.friction[np.asarray(results.drop.reachedMagnets, dtype=bool)]
    tolerated = results.factor[(results.radius < 1) & (results.peaks < results.zone_a)].min()
    rotor_weight = results.parameters.gravity_mps2 * 11.7
    dropped_force = results.drop.peakContact_N[list(results.friction).index(0.05)]
    missed_magnets = ~np.asarray(results.drop.reachedMagnets, dtype=bool)
    contact_time = np.max(np.asarray(results.drop.contactAfterPower_s)[missed_magnets])
    return {
        "bend1Hz": f"{results.bending[0]:.0f}",
        "bend2Hz": f"{results.bending[1]:.0f}",
        "bend1Rpm": grouped(round(results.bending[0] * 60, -2)),
        "topHz": f"{results.parameters.speed.max_rpm / 60:.0f}",
        "flexWorstDb": f"{decibels(results.flexible.peakSensitivity.max()):.1f}",
        "bend1Damping": f"{100 * results.flexible.bendingDamping[:, 0].min():.0f}",
        "forcePlain": f"{results.cancel.force_N[top, 0]:.0f}",
        "forceCancelled": f"{results.cancel.force_N[top, 1]:.0f}",
        "forceCut": f"{100 * (1 - results.cancel.force_N[top, 1] / results.cancel.force_N[top, 0]):.0f}",
        "dropOffMs": f"{1000 * results.parameters.drop.offTime_s:.0f}",
        "dropPeak": f"{results.drop.peakContact_N[list(results.friction).index(0.05)]:.0f}",
        "dropWeights": f"{dropped_force / rotor_weight:.0f}",
        "dropContactMs": f"{1000 * contact_time:.1f}",
        "frictionSafe": f"{survived.max():g}",
        "frictionLost": f"{lost.min():g}" if lost.size else "none",
        "dropPhases": f"{np.size(results.drop.lifted)}",
        "toleratedSoftening": f"{100 * (1 - tolerated):.0f}",
        "actualSoftening": f"{100 * (1 - results.identify.actual[0]):.0f}",
        "beforeStableTo": grouped(results.identify.before.stableUpTo_rpm),
        "measuredPoints": f"{np.size(results.identify.measuredAt_Hz)}",
    }


def flexible_numbers(load):
    results = load_flexible_results(load)
    numbers = flexible_numbers_for_text(results)
    charts = {
        "bendingShapes": bending_shapes_chart(results),
        "flexSensitivity": flex_sensitivity_chart(results),
        "cancelForce": cancel_force_chart(results),
        "dropTable": drop_table_table(results),
        "identified": identified_chart(results),
        "tolerance": tolerance_chart(results),
    }
    view = {
        "clearance": 1e6 * results.parameters.backup.clearance_m,
        "airGap": 1e6 * results.parameters.bearing.airGap_m,
        "offTime": results.parameters.drop.offTime_s,
        "runs": [],
    }
    for f in SHOWN_FRICTIONS:
        k = int(np.argmin(np.abs(results.friction - f)))
        run = results.drop.runs[k]
        time = np.asarray(run.time_s)
        rows = np.arange(0, np.count_nonzero(time < results.parameters.drop.offTime_s + 0.08))
        path = 1e6 * np.asarray(run.bearing_m)[rows]
        lost_run = bool(np.asarray(results.drop.reachedMagnets, dtype=bool)[k])
        if lost_run:
            path = path[: int(np.flatnonzero(np.any(path != 0, axis=1))[-1]) + 1]
        view["runs"].append(
            {
                "friction": f,
                "lost": lost_run,
                "step": round(float(time[1] - time[0]), 6),
                "path": [[round(float(v), 1) for v in column] for column in path.T],
            }
        )
    return numbers, charts, view
