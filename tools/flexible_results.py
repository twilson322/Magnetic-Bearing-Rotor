"""Numbers, charts and the drop view for the flexible-rotor studies (Parts 2 and 3) of the rotor page."""
import math
import sys

import numpy as np

SHOWN_FRICTIONS = (0.05, 0.2, 0.3)


def rounded(values, digits):
    return [None if not math.isfinite(v) else round(float(v), digits) for v in np.ravel(values)]


def decibels(ratio):
    return 20 * np.log10(ratio)


def grouped(value):
    return f"{value:,.0f}"


def flexible_numbers(load):
    flexible, p = load("flexible")
    cancel, _ = load("cancel")
    drop, _ = load("drop")
    identify, _ = load("identify")
    zone_a = 9.5
    if flexible.radius.max() >= 1 or decibels(flexible.peakSensitivity.max()) >= zone_a:
        sys.exit("the new controller leaves zone A; update the text")
    if flexible.pidRadius.min() <= 1:
        sys.exit("the PID now holds the flexible rotor at some speed; update the text")
    if not np.all(drop.lifted) or identify.before.radius <= 1 or identify.before.radiusAtRest >= 1 or identify.after.radius >= 1:
        sys.exit("a drop or identification claim no longer holds; update the text")
    bending = flexible.frequency_Hz[2:]
    critical = np.asarray(cancel.rpm)[np.argmax(np.where(np.asarray(cancel.rpm) > 15000, np.asarray(cancel.sensor_m)[:, 0], 0))]
    top = -1
    friction = np.asarray(drop.friction)
    survived = friction[~np.asarray(drop.reachedMagnets, dtype=bool)]
    lost = friction[np.asarray(drop.reachedMagnets, dtype=bool)]
    factor, radius = np.asarray(identify.modulusFactor), np.asarray(identify.modulusRadius)
    peaks = decibels(np.asarray(identify.modulusPeak))
    if max(abs(identify.foundBending_Hz[0] / identify.actualBending_Hz[0] - 1), np.max(np.abs(np.asarray(identify.found) / np.asarray(identify.actual) - 1))) > 0.01:
        sys.exit('the identification is no longer within 1%; update the text')
    tolerated = factor[(radius < 1) & (peaks < zone_a)].min()
    error = np.abs(np.asarray(identify.found) / np.asarray(identify.actual) - 1)
    numbers = {
        "bend1Hz": f"{bending[0]:.0f}", "bend2Hz": f"{bending[1]:.0f}", "bend1Rpm": grouped(round(bending[0] * 60, -2)), "topHz": f"{p.speed.max_rpm / 60:.0f}",
        "flexElements": f"{int(p.flex.elements)}", "pidGrowTimes": f"{math.exp(flexible.pidGrowth_per_s * 0.01):.1f}", "pidFailHz": f"{flexible.pidFrequency_Hz:.0f}",
        "flexWorstDb": f"{decibels(flexible.peakSensitivity.max()):.1f}", "bend1Damping": f"{100 * flexible.bendingDamping[:, 0].min():.0f}", "bend2Damping": f"{100 * flexible.bendingDamping[:, 1].min():.0f}",
        "designedModes": f"{int(p.lqg.designModes)}", "simulatedModes": f"{int(p.flex.bendingModes)}", "scheduleCount": f"{np.size(p.lqg.schedule_rpm)}",
        "forcePlain": f"{cancel.force_N[top, 0]:.0f}", "forceCancelled": f"{cancel.force_N[top, 1]:.0f}", "forceCut": f"{100 * (1 - cancel.force_N[top, 1] / cancel.force_N[top, 0]):.0f}",
        "currentPlain": f"{cancel.current_A[top, 0]:.2f}", "currentCancelled": f"{cancel.current_A[top, 1]:.2f}",
        "criticalRpm": grouped(critical), "runupImpellerPlain": f"{1e6 * cancel.plain.impeller_m.max():.1f}", "runupImpellerCancelled": f"{1e6 * cancel.cancelled.impeller_m.max():.1f}",
        "dropOffMs": f"{1000 * p.drop.offTime_s:.0f}", "dropPeak": f"{drop.peakContact_N[list(friction).index(0.05)]:.0f}", "dropWeights": f"{drop.peakContact_N[list(friction).index(0.05)] / (p.gravity_mps2 * 11.7):.0f}",
        "dropContactMs": f"{1000 * np.max(np.asarray(drop.contactAfterPower_s)[~np.asarray(drop.reachedMagnets, dtype=bool)]):.1f}",
        "frictionSafe": f"{survived.max():g}", "frictionLost": f"{lost.min():g}" if lost.size else "none", "dropPhases": f"{np.size(drop.lifted)}",
        "whirlTimeMs": f"{1000 * np.asarray(drop.timeToMagnets_s)[list(friction).index(lost.min())]:.0f}" if lost.size else "none",
        "toleratedSoftening": f"{100 * (1 - tolerated):.0f}", "actualSoftening": f"{100 * (1 - identify.actual[0]):.0f}",
        "foundStiffnessError": f"{100 * error[0]:.1f}", "foundBendError": f"{100 * abs(identify.foundBending_Hz[0] / identify.actualBending_Hz[0] - 1):.1f}", "foundMagnetError": f"{100 * error[1:].max():.0f}",
        "actualBend": f"{identify.actualBending_Hz[0]:.0f}", "foundBend": f"{identify.foundBending_Hz[0]:.0f}", "afterDb": f"{decibels(identify.after.peak):.1f}",
        "beforeStableTo": grouped(identify.before.stableUpTo_rpm), "measuredPoints": f"{np.size(identify.measuredAt_Hz)}",
    }
    rpm = np.asarray(flexible.rpm)
    z = 1000 * np.asarray(flexible.nodeZ)
    shape = np.asarray(flexible.nodeShape)
    cancel_rpm = np.asarray(cancel.rpm)
    curve = np.asarray(identify.curveAt_Hz)
    micrometres_per_amp = lambda magnitude: 1e6 * np.asarray(magnitude)
    charts = {
        "bendingShapes": {"type": "line", "x": rounded(z, 0), "xLabel": "Position along the shaft, mm", "yLabel": "Bending, scaled to 1", "digits": 2, "xDigits": 0,
                          "series": [{"name": f"First bending mode, {bending[0]:.0f} Hz", "y": rounded(shape[:, 2] / np.abs(shape[:, 2]).max(), 3)},
                                     {"name": f"Second bending mode, {bending[1]:.0f} Hz", "y": rounded(shape[:, 3] / np.abs(shape[:, 3]).max(), 3)}],
                          "events": [{"x": round(1000 * float(b)), "label": f"Bearing {name}"} for b, name in zip(p.bearing.position_m, "AB")], "height": 260},
        "flexSensitivity": {"type": "line", "x": rounded(rpm, 0), "xLabel": "Spin speed, rpm", "yLabel": "Peak sensitivity, dB", "digits": 2, "xDigits": 0,
                            "series": [{"name": "New controller on the flexible rotor", "y": rounded(decibels(np.asarray(flexible.peakSensitivity)), 3)}],
                            "references": [{"y": 9.54, "label": "Zone A ends, 9.5 dB"}, {"y": 12.04, "label": "Zone B ends, 12 dB"}], "yRange": [0, 14], "yTicks": [0, 4, 8, 12], "height": 240},
        "cancelForce": {"type": "line", "x": rounded(cancel_rpm, 0), "xLabel": "Spin speed, rpm", "yLabel": "Rotating force on the bearings, N", "digits": 1, "xDigits": 0,
                        "series": [{"name": "Controller alone", "y": rounded(np.asarray(cancel.force_N)[:, 0], 2)}, {"name": "With unbalance cancellation", "y": rounded(np.asarray(cancel.force_N)[:, 1], 2)}], "height": 260},
        "dropTable": {"type": "table", "columns": ["Friction in the backup bearings", "Largest contact force", "What the rotor does", "After the power returns"],
                      "rows": [[f"{f:g}", "Not meaningful" if hit else f"{force:.0f} N", "Whirls backward into the magnets" if hit else "Bounces and settles at the bottom",
                                "Lost" if hit else f"Off the bearing in {1000 * t:.1f} ms"] for f, force, hit, t in zip(friction, drop.peakContact_N, np.asarray(drop.reachedMagnets, dtype=bool), drop.contactAfterPower_s)]},
        "identified": {"type": "line", "logX": True, "logY": True, "x": rounded(curve, 1), "xLabel": "Frequency, Hz", "yLabel": "Sensor motion per ampere, µm/A", "digits": 2, "xDigits": 0,
                       "series": [{"name": "Rotor as designed", "y": [float(f"{v:.4g}") for v in micrometres_per_amp(identify.modelCurve)]},
                                  {"name": "Rotor found from the measurement", "y": [float(f"{v:.4g}") for v in micrometres_per_amp(identify.fittedCurve)]},
                                  {"name": "Measured", "y": [float(f"{v:.4g}") for v in np.interp(np.log(curve), np.log(identify.measuredAt_Hz), micrometres_per_amp(identify.measured))]}],
                       "xTicks": [20, 50, 100, 200, 500, 1000], "height": 290},
        "tolerance": {"type": "line", "markers": True, "x": rounded(factor, 2), "xLabel": "Actual shaft stiffness over the modeled one", "yLabel": "Peak sensitivity at the worst speed, dB", "digits": 1, "xDigits": 2,
                      "series": [{"name": "Stable", "y": rounded(np.where(radius < 1, peaks, np.nan), 2)}], "references": [{"y": 9.54, "label": "Zone A ends, 9.5 dB"}], "height": 240},
    }
    view = {"clearance": 1e6 * p.backup.clearance_m, "airGap": 1e6 * p.bearing.airGap_m, "offTime": p.drop.offTime_s, "runs": []}
    for f in SHOWN_FRICTIONS:
        k = int(np.argmin(np.abs(friction - f)))
        run = drop.runs[k]
        time = np.asarray(run.time_s)
        rows = np.arange(0, np.count_nonzero(time < p.drop.offTime_s + 0.08))
        path = 1e6 * np.asarray(run.bearing_m)[rows]
        lost_run = bool(np.asarray(drop.reachedMagnets, dtype=bool)[k])
        if lost_run:
            path = path[: int(np.flatnonzero(np.any(path != 0, axis=1))[-1]) + 1]
        view["runs"].append({"friction": f, "lost": lost_run, "step": round(float(time[1] - time[0]), 6), "path": [[round(float(v), 1) for v in column] for column in path.T]})
    return numbers, charts, view
