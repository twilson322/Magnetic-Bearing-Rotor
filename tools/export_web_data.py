"""Fills docs/page.template.json and docs/README.template.md with numbers, charts and the simulation data
from the saved studies, and writes the project page's data file, its entry in the site registry and
README.md.

Run from the repository root after the studies and tests:
    python3 tools/export_web_data.py <site project folder> <site registry projects.json>
Every number on the page and in the README comes from results/. The script stops if a study no longer
supports a sentence the template states.
"""
import json
import math
import re
import sys
from pathlib import Path

import numpy as np
import scipy.io as sio

from flexible_results import flexible_numbers

SLUG = "magnetic-bearing-rotor"
SITE_URL = f"https://whoistristanwilson.com/{SLUG}/"
DRAW_SCALE = 60
SLOWDOWN = 8
ZONE_LIMITS = (3, 4, 5)
CHANNELS = ["bearing A's horizontal axis", "bearing A's vertical axis", "bearing B's horizontal axis", "bearing B's vertical axis"]
CHANNEL_NAMES = ["Bearing A horizontal", "Bearing A vertical", "Bearing B horizontal", "Bearing B vertical"]


def load(name):
    data = sio.loadmat(Path("results") / f"{name}.mat", squeeze_me=True, struct_as_record=False)
    return data["result"], data["p"]


def plain(value):
    if hasattr(value, "_fieldnames"):
        return {field: plain(getattr(value, field)) for field in value._fieldnames}
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    return value


def rounded(values, digits):
    return [None if not math.isfinite(v) else round(float(v), digits) for v in np.ravel(values)]


def fixed(value, digits):
    return f"{value:.{digits}f}"


def grouped(value):
    return f"{value:,.0f}"


def test_summary():
    lines = [line for line in Path("results/tests.txt").read_text().splitlines() if re.search(r"\b(PASS|FAIL)\b", line)]
    failed = [line for line in lines if "FAIL" in line]
    if failed:
        sys.exit("tests failed, fix them before exporting:\n" + "\n".join(failed))
    seconds = sum(float(m.group(1)) for line in lines for m in [re.search(r"\(([\d.]+) s\)", line)] if m)
    return {"testCount": str(len(lines)), "testSeconds": f"{10 * math.ceil(seconds / 10):.0f}"}


def fill(value, numbers):
    if isinstance(value, str):
        missing = set(re.findall(r"{(\w+)}", value)) - numbers.keys()
        if missing:
            sys.exit(f"template uses numbers the exporter does not compute: {', '.join(sorted(missing))}")
        return value.format(**numbers)
    if isinstance(value, list):
        return [fill(v, numbers) for v in value]
    if isinstance(value, dict):
        return {k: fill(v, numbers) for k, v in value.items()}
    return value


def complex_pairs(values, digits=10):
    values = np.atleast_2d(values)
    return [[[float(f"{v.real:.{digits}g}"), float(f"{v.imag:.{digits}g}")] for v in row] for row in values]


def scientific(value):
    mantissa, exponent = f"{value:.0e}".split("e")
    superscript = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
    return f"{mantissa} × 10{str(int(exponent)).translate(superscript)}"


def mass_properties(p):
    radius = p.shaft.diameter_m / 2
    shaft_mass = p.shaft.density_kgpm3 * math.pi * radius ** 2 * p.shaft.length_m
    table = np.atleast_2d(p.disks.table)
    masses = np.concatenate([[shaft_mass], table[:, 0]])
    positions = np.concatenate([[p.shaft.length_m / 2], table[:, 3]])
    mass = masses.sum()
    center = (masses * positions).sum() / mass
    own = np.concatenate([[shaft_mass * (3 * radius ** 2 + p.shaft.length_m ** 2) / 12], table[:, 2]])
    transverse = (own + masses * (positions - center) ** 2).sum()
    polar = shaft_mass * radius ** 2 / 2 + table[:, 1].sum()
    bearings = np.atleast_1d(p.bearing.position_m)
    share_b = (center - bearings[0]) / (bearings[1] - bearings[0])
    return mass, center, transverse, polar, share_b


def main(site_folder, registry_path):
    campbell, p = load("campbell")
    sensitivity, _ = load("sensitivity")
    lift, _ = load("lift")
    runup, _ = load("runup")
    step, _ = load("step")
    gain_map, _ = load("map")
    mass, center, transverse, polar, share_b = mass_properties(p)
    table = np.atleast_2d(p.disks.table)
    zone_a_db = 20 * math.log10(ZONE_LIMITS[0])

    # Sentences the template states, checked against the data.
    if not sensitivity.worst_dB < zone_a_db:
        sys.exit("the worst sensitivity peak is no longer inside zone A; update the text")
    peaks = np.atleast_2d(sensitivity.channelPeaks)
    worst = int(np.argmax(peaks.max(axis=0)))
    other = 3 if worst < 2 else 0
    if lift.touchesAgain:
        sys.exit("the rotor touches the backup bearings again after lifting; update the lift text")
    if runup.contact or runup.shareOfZoneA > 0.15:
        sys.exit("the run-up no longer uses about a tenth of zone A; update the heading")
    if not (runup.gradeLimit.voltage_mps < runup.gradeLimit.current_mps < runup.gradeLimit.zoneA_mps):
        sys.exit("the order of the balance-grade limits changed; update the run-up text")
    if abs(step.limited_N - step.unlimited_N) > 1e-9:
        sys.exit("the voltage limit now changes the largest sudden load; update the step text")
    if np.max(np.abs(step.failedResponse.reference_A)) < p.amplifier.maxCurrent_A - p.bearing.biasCurrent_A - 1e-9:
        sys.exit("the failing load no longer clips the current; update the step text")
    if not (step.noiseVoltageShare == 0 and step.first.noiseVoltageShare > 0):
        sys.exit("the noise-at-the-voltage-limit comparison changed; update the tuning entry")
    if campbell.springCheck.largestRelativeDifference > 1e-12:
        sys.exit("the spring check is no longer at machine precision; update the heading")

    forward = np.atleast_2d(campbell.forward_Hz)
    backward = np.atleast_2d(campbell.backward_Hz)
    damping = np.concatenate([np.ravel(campbell.forwardDamping), np.ravel(campbell.backwardDamping)])
    rpm = np.atleast_1d(campbell.rpm)
    first = p.study.firstTuning
    first_filter_rate = 2 * math.pi * first.derivativeFilter_Hz / p.control.rate_Hz
    step_ms = 1000 / p.control.rate_Hz
    linear_rpm = np.atleast_1d(runup.linear.rpm)
    voltage_rpm = linear_rpm[np.argmax(np.max(np.abs(np.atleast_2d(runup.linear.voltagePerGrade)), axis=1))]
    operating_b = abs(mass * p.gravity_mps2 * share_b / p.bearing.forceCurrentGain_NpA)
    numbers = {
        "massKg": fixed(mass, 1), "maxRpm": grouped(p.speed.max_rpm), "controlRateKhz": f"{p.control.rate_Hz / 1000:.0f}",
        "worstDb": fixed(sensitivity.worst_dB, 2), "worstChannel": CHANNELS[worst], "worstHz": f"{sensitivity.worstFrequency_Hz:.0f}", "zoneALimitDb": fixed(zone_a_db, 1),
        "sensitivitySpread": f"{math.ceil(100 * (np.max(sensitivity.peak_dB) - np.min(sensitivity.peak_dB))) / 100:.2f}",
        "inertiaRatioPercent": f"{100 * polar / transverse:.1f}",
        "runupMaxUm": fixed(1e6 * runup.maxMeasured_m, 1), "zoneSharePercent": f"{100 * runup.shareOfZoneA:.0f}", "zoneAUm": f"{1e6 * runup.zoneA_m:.0f}",
        "zoneAPercent": f"{100 * p.iso.zoneALimit:.0f}", "runupSeconds": f"{p.sim.runupDuration_s:.0f}", "grade": f"{1000 * p.unbalance.grade_mps:g}",
        "noiseUm": f"{1e6 * p.sensor.noise_m:g}", "runoutUm": f"{1e6 * p.sensor.runout_m:g}",
        "linearMaxOrbitUm": fixed(1e6 * runup.linear.maxOrbit_m, 1), "linearMaxOrbitRpm": grouped(runup.linear.maxOrbitRpm),
        "gradeVoltage": f"{1000 * runup.gradeLimit.voltage_mps:.0f}", "gradeCurrent": f"{1000 * runup.gradeLimit.current_mps:.0f}",
        "gradeZoneA": f"{1000 * runup.gradeLimit.zoneA_mps:.0f}", "gradeMargin": f"{math.floor(runup.gradeLimit.voltage_mps / p.unbalance.grade_mps):.0f}",
        "settleMs": f"{1000 * lift.settle_s:.0f}", "settleBandUm": f"{1e6 * p.study.settleBand_m:.0f}", "liftoffMs": fixed(1000 * lift.liftoff_s, 1),
        "overshootUm": f"{1e6 * lift.overshoot_m:.0f}", "liftSaturationMs": fixed(1000 * lift.voltageSaturatedFor_s, 1), "liftPeakCurrent": fixed(lift.peakReference_A, 0),
        "stepN": f"{step.limited_N:.0f}", "stepUnlimitedN": f"{step.unlimited_N:.0f}", "failN": f"{step.failedResponse.load_N:.0f}", "staticN": f"{step.static_N:.0f}",
        "firstStepN": f"{step.first.limited_N:.0f}", "firstDb": fixed(step.first.sensitivityPeak_dB, 2), "firstFilterHz": f"{first.derivativeFilter_Hz:.0f}",
        "noiseShareFirst": f"{100 * step.first.noiseVoltageShare:.2f}", "filterHz": f"{p.control.derivativeFilter_Hz:.0f}",
        "dbGiven": fixed(step.sensitivityPeak_dB - step.first.sensitivityPeak_dB, 1), "stepGainPercent": f"{100 * (step.limited_N / step.first.limited_N - 1):.0f}",
        "derivativeFactor": fixed(first_filter_rate / (1 - math.exp(-first_filter_rate)), 2),
        "operatingCurrentB": fixed(operating_b, 2), "stiffnessRiseB": f"{100 * (operating_b / p.bearing.biasCurrent_A) ** 2:.0f}",
        "springCheck": scientific(campbell.springCheck.largestRelativeDifference),
        "critical1": grouped(campbell.critical_rpm[0]), "critical2": grouped(campbell.critical_rpm[1]),
        "minDampingPercent": f"{math.floor(100 * damping.min()):.0f}", "standstillSplit": fixed(abs(backward[0, 0] - forward[0, 0]), 1),
        "shaftLengthMm": f"{1000 * p.shaft.length_m:.0f}", "shaftDiameterMm": f"{1000 * p.shaft.diameter_m:.0f}",
        "biasA": f"{p.bearing.biasCurrent_A:g}", "airGapMm": f"{1000 * p.bearing.airGap_m:g}", "maxCurrentA": f"{p.amplifier.maxCurrent_A:g}",
        "maxVoltageV": f"{p.amplifier.maxVoltage_V:g}", "eddyUs": f"{1e6 * p.coil.eddyLag_s:.0f}", "clearanceUm": f"{1e6 * p.backup.clearance_m:.0f}",
        "sensorOffsetMm": f"{1000 * abs(np.atleast_1d(p.sensor.position_m)[0] - np.atleast_1d(p.bearing.position_m)[0]):.0f}",
        "impellerKg": f"{table[2, 0]:g}", "motorKg": f"{table[1, 0]:g}", "collarKg": f"{table[0, 0]:g}", "bearingBShare": f"{100 * share_b:.0f}",
        "slowdown": str(SLOWDOWN), "toleranceN": f"{p.study.stepTolerance_N:g}", "drawScale": str(DRAW_SCALE), "siteUrl": SITE_URL,
    }
    numbers.update(test_summary())

    lift_time = np.atleast_1d(lift.time_s)
    lift_keep = lift_time <= 0.15
    lift_bearing = np.atleast_2d(lift.bearing_m)
    run_rpm = np.atleast_1d(runup.binRpm)
    measured = np.atleast_2d(runup.binMeasured_m)
    held = step.limitedResponse
    failed = step.failedResponse
    held_time = np.atleast_1d(held.time_s)
    stride = 5
    sens_f = np.atleast_1d(sensitivity.frequencies_Hz)
    standstill = np.atleast_2d(sensitivity.standstill)
    full = np.atleast_2d(sensitivity.fullSpeed)
    one_per_rev = rpm / 60
    charts = {
        "campbell": {"type": "line", "x": rounded(rpm, 0), "xLabel": "Spin speed, rpm", "yLabel": "Whirl frequency, Hz", "digits": 1, "xDigits": 0,
                     "series": [{"name": "Forward whirl, first mode", "y": rounded(forward[:, 0], 2), "color": 1},
                                {"name": "Forward whirl, second mode", "y": rounded(forward[:, 1], 2), "color": 1},
                                {"name": "Backward whirl, first mode", "y": rounded(backward[:, 0], 2), "color": 2},
                                {"name": "Backward whirl, second mode", "y": rounded(backward[:, 1], 2), "color": 2},
                                {"name": "Once per revolution", "y": rounded(np.where(one_per_rev <= 200, one_per_rev, np.nan), 2), "color": 3}],
                     "legend": [{"name": "Forward whirl modes, turning with the spin", "color": 1}, {"name": "Backward whirl modes", "color": 2}, {"name": "Once per revolution", "color": 3}],
                     "events": [{"x": round(float(c), 0), "label": f"Critical speed, {grouped(c)} rpm"} for c in campbell.critical_rpm],
                     "yRange": [0, 200], "yTicks": [0, 50, 100, 150, 200], "height": 300},
        "sensitivity": {"type": "line", "logX": True, "x": rounded(sens_f, 2), "xLabel": "Frequency, Hz", "yLabel": "Sensitivity, dB", "digits": 2, "xDigits": 0,
                        "series": [{"name": f"{CHANNEL_NAMES[worst]}, standstill", "y": rounded(20 * np.log10(standstill[worst]), 3)},
                                   {"name": f"{CHANNEL_NAMES[worst]}, {numbers['maxRpm']} rpm", "y": rounded(20 * np.log10(full[worst]), 3)},
                                   {"name": f"{CHANNEL_NAMES[other]}, standstill", "y": rounded(20 * np.log10(standstill[other]), 3)}],
                        "references": [{"y": round(zone_a_db, 2), "label": "Zone A ends, 9.5 dB"}, {"y": round(20 * math.log10(ZONE_LIMITS[1]), 2), "label": "Zone B ends, 12 dB"}],
                        "xTicks": [1, 10, 100, 1000], "yRange": [-40, 20], "yTicks": [-40, -30, -20, -10, 0, 10, 20], "height": 290},
        "lift": {"type": "line", "x": rounded(1000 * lift_time[lift_keep], 2), "xLabel": "Time, ms", "yLabel": "Vertical position of the journal, µm", "digits": 1, "xDigits": 1,
                 "series": [{"name": "Bearing A", "y": rounded(1e6 * lift_bearing[lift_keep, 1], 2)}, {"name": "Bearing B", "y": rounded(1e6 * lift_bearing[lift_keep, 3], 2)}],
                 "references": [{"y": -round(1e6 * p.backup.clearance_m), "label": "Backup bearing"}, {"y": 0, "label": "Center"}],
                 "yRange": [-300, 60], "yTicks": [-250, -200, -150, -100, -50, 0, 50], "height": 280},
        "runup": {"type": "line", "x": rounded(run_rpm, 0), "xLabel": "Spin speed, rpm", "yLabel": "Largest measured displacement, µm", "digits": 2, "xDigits": 0,
                  "series": [{"name": "Bearing A sensors", "y": rounded(1e6 * measured[:, 0], 3)}, {"name": "Bearing B sensors", "y": rounded(1e6 * measured[:, 1], 3)}],
                  "references": [{"y": round(1e6 * runup.zoneA_m, 1), "label": f"Zone A limit, {numbers['zoneAUm']} µm"}],
                  "yRange": [0, 80], "yTicks": [0, 20, 40, 60, 80], "height": 280},
        "step": {"type": "line", "x": rounded(1000 * held_time[::stride], 2), "xLabel": "Time, ms", "yLabel": "Vertical position at bearing B, µm", "digits": 1, "xDigits": 1,
                 "series": [{"name": f"{numbers['stepN']} N load, held", "y": rounded(1e6 * np.atleast_2d(held.bearing_m)[::stride, 3], 2)},
                            {"name": f"{numbers['failN']} N load, touches down", "y": rounded(1e6 * np.atleast_2d(failed.bearing_m)[::stride, 3], 2)}],
                 "references": [{"y": -round(1e6 * p.backup.clearance_m), "label": "Backup bearing"}],
                 "yRange": [-300, 50], "yTicks": [-250, -200, -150, -100, -50, 0], "height": 280},
    }

    flexible_values, flexible_charts, drop_view = flexible_numbers(load)
    numbers.update(flexible_values)
    charts.update(flexible_charts)
    template = json.loads(Path("docs/page.template.json").read_text())
    for result in template["results"]:
        result["chart"] = charts[result["chart"].lstrip("@")]
    content = fill(template, numbers)

    params = plain(p)
    peak_db = np.atleast_2d(gain_map.peak_dB)
    data = {
        "content": content,
        "parameters": {key: params[key] for key in ("gravity_mps2", "shaft", "disks", "bearing", "sensor", "coil", "amplifier", "backup", "control", "unbalance", "speed", "sim", "iso", "study")},
        "drop": drop_view,
        "drawScale": DRAW_SCALE, "slowdown": SLOWDOWN, "zoneLimits": list(ZONE_LIMITS),
        "campbell": {"rpm": rounded(rpm, 0), "forward": [rounded(forward[:, j], 3) for j in range(2)], "backward": [rounded(backward[:, j], 3) for j in range(2)],
                     "critical": rounded(campbell.critical_rpm, 1)},
        "unbalance": {"rpm": rounded(linear_rpm, 0), "sensor": complex_pairs(runup.linear.sensorPerGrade), "current": complex_pairs(runup.linear.currentPerGrade),
                      "voltage": complex_pairs(runup.linear.voltagePerGrade), "voltageRpm": float(voltage_rpm)},
        "map": {"proportional": rounded(gain_map.proportional_Apm, 1), "derivative": rounded(gain_map.derivative_Aspm, 3),
                "peak_dB": [[None if not math.isfinite(v) else round(float(v), 3) for v in row] for row in peak_db]},
        "study": {"stepN": round(float(step.limited_N), 3), "firstStepN": round(float(step.first.limited_N), 3), "worstDb": round(float(sensitivity.worst_dB), 3),
                  "standstillDb": round(float(sensitivity.peak_dB[0]), 4)},
        "check": {"liftTime": rounded(lift_time[lift_keep][::5], 5), "liftA": [float(f"{v:.8g}") for v in lift_bearing[lift_keep, 1][::5]],
                  "liftB": [float(f"{v:.8g}") for v in lift_bearing[lift_keep, 3][::5]],
                  "sensitivityHz": rounded(sens_f[::20], 4), "sensitivity": [[float(f"{v:.8g}") for v in standstill[ch, ::20]] for ch in range(4)]},
    }
    target = Path(site_folder) / "data" / "rotor.json"
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(json.dumps(data, separators=(",", ":"), ensure_ascii=False) + "\n")

    registry = json.loads(Path(registry_path).read_text())
    entry = next((project for project in registry["projects"] if project["slug"] == SLUG), None)
    if entry is None:
        sys.exit(f"{SLUG} is not in {registry_path}; add its entry first")
    entry.update({"summary": content["summary"], "coverAlt": content["coverAlt"], "tools": ["MATLAB"]})
    Path(registry_path).write_text(json.dumps(registry, indent=2, ensure_ascii=False) + "\n")

    Path("README.md").write_text(fill(Path("docs/README.template.md").read_text(), numbers))
    print(f"wrote {target} ({target.stat().st_size // 1024} KB) and README.md, and updated {SLUG} in {registry_path}")
    print(json.dumps({k: v for k, v in numbers.items() if k != "siteUrl"}, ensure_ascii=False))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
