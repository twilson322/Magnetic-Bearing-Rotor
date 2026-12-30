"""Fills docs/page.template.json and docs/README.template.md with numbers, charts and the simulation
data from the saved studies, and writes the project page's data file, its entry in the site
registry and README.md.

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
from types import SimpleNamespace

import numpy as np
import scipy.io as sio
from flexible_results import flexible_numbers

SLUG = "magnetic-bearing-rotor"
SITE_URL = f"https://whoistristanwilson.com/{SLUG}/"
DRAW_SCALE = 60
SLOWDOWN = 8
ZONE_LIMITS = (3, 4, 5)
CHANNELS = [
    "bearing A's horizontal axis",
    "bearing A's vertical axis",
    "bearing B's horizontal axis",
    "bearing B's vertical axis",
]
CHANNEL_NAMES = [
    "Bearing A horizontal",
    "Bearing A vertical",
    "Bearing B horizontal",
    "Bearing B vertical",
]


def load(name):
    data = sio.loadmat(Path("results") / f"{name}.mat", squeeze_me=True, struct_as_record=False)
    return (data["result"], data["p"])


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
    lines = [
        line
        for line in Path("results/tests.txt").read_text().splitlines()
        if re.search("\\b(PASS|FAIL)\\b", line)
    ]
    failed = [line for line in lines if "FAIL" in line]
    if failed:
        sys.exit("tests failed, fix them before exporting:\n" + "\n".join(failed))
    seconds = sum(
        float(m.group(1)) for line in lines for m in [re.search("\\(([\\d.]+) s\\)", line)] if m
    )
    return {"testCount": str(len(lines)), "testSeconds": f"{10 * math.ceil(seconds / 10):.0f}"}


def fill(value, numbers):
    if isinstance(value, str):
        missing = set(re.findall("{(\\w+)}", value)) - numbers.keys()
        if missing:
            sys.exit(
                f"template uses numbers the exporter does not compute: {', '.join(sorted(missing))}"
            )
        return value.format(**numbers)
    if isinstance(value, list):
        return [fill(v, numbers) for v in value]
    if isinstance(value, dict):
        return {k: fill(v, numbers) for k, v in value.items()}
    return value


def complex_pairs(values, digits=10):
    values = np.atleast_2d(values)
    return [
        [[float(f"{v.real:.{digits}g}"), float(f"{v.imag:.{digits}g}")] for v in row]
        for row in values
    ]


def scientific(value):
    mantissa, exponent = f"{value:.0e}".split("e")
    superscript = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
    return f"{mantissa} × 10{str(int(exponent)).translate(superscript)}"


def mass_properties(parameters):
    radius = parameters.shaft.diameter_m / 2
    shaft_mass = parameters.shaft.density_kgpm3 * math.pi * radius**2 * parameters.shaft.length_m
    table = np.atleast_2d(parameters.disks.table)
    masses = np.concatenate([[shaft_mass], table[:, 0]])
    positions = np.concatenate([[parameters.shaft.length_m / 2], table[:, 3]])
    mass = masses.sum()
    center = (masses * positions).sum() / mass
    own = np.concatenate(
        [[shaft_mass * (3 * radius**2 + parameters.shaft.length_m**2) / 12], table[:, 2]]
    )
    transverse = (own + masses * (positions - center) ** 2).sum()
    polar = shaft_mass * radius**2 / 2 + table[:, 1].sum()
    bearings = np.atleast_1d(parameters.bearing.position_m)
    share_b = (center - bearings[0]) / (bearings[1] - bearings[0])
    return (mass, center, transverse, polar, share_b)


def lift_chart(parameters, lift_time, lift_keep, lift_bearing):
    return {
        "type": "line",
        "x": rounded(1000 * lift_time[lift_keep], 2),
        "xLabel": "Time, ms",
        "yLabel": "Height of the shaft, µm",
        "digits": 1,
        "xDigits": 1,
        "series": [
            {"name": "Bearing A", "y": rounded(1000000.0 * lift_bearing[lift_keep, 1], 2)},
            {"name": "Bearing B", "y": rounded(1000000.0 * lift_bearing[lift_keep, 3], 2)},
        ],
        "references": [
            {"y": -round(1000000.0 * parameters.backup.clearance_m), "label": "Backup bearing"},
            {"y": 0, "label": "Center"},
        ],
        "yRange": [-300, 60],
        "yTicks": [-250, -200, -150, -100, -50, 0, 50],
        "height": 280,
    }


def step_chart(parameters, step, numbers):
    held = step.limitedResponse
    failed = step.failedResponse
    held_time = np.atleast_1d(held.time_s)
    stride = 5
    return {
        "type": "line",
        "x": rounded(1000 * held_time[::stride], 2),
        "xLabel": "Time, ms",
        "yLabel": "Height of the shaft at bearing B, µm",
        "digits": 1,
        "xDigits": 1,
        "series": [
            {
                "name": f"{numbers['stepN']} N load, held",
                "y": rounded(1000000.0 * np.atleast_2d(held.bearing_m)[::stride, 3], 2),
            },
            {
                "name": f"{numbers['failN']} N load, touches down",
                "y": rounded(1000000.0 * np.atleast_2d(failed.bearing_m)[::stride, 3], 2),
            },
        ],
        "references": [
            {"y": -round(1000000.0 * parameters.backup.clearance_m), "label": "Backup bearing"}
        ],
        "yRange": [-300, 50],
        "yTicks": [-250, -200, -150, -100, -50, 0],
        "height": 280,
    }


def numbers_for_text(campbell, parameters, sensitivity, lift, runup, step, zone_a_db):
    mass, center, transverse, polar, share_b = mass_properties(parameters)
    table = np.atleast_2d(parameters.disks.table)
    damping = np.concatenate(
        [np.ravel(campbell.forwardDamping), np.ravel(campbell.backwardDamping)]
    )
    return {
        "massKg": fixed(mass, 1),
        "maxRpm": grouped(parameters.speed.max_rpm),
        "controlRateKhz": f"{parameters.control.rate_Hz / 1000:.0f}",
        "worstDb": fixed(sensitivity.worst_dB, 2),
        "zoneALimitDb": fixed(zone_a_db, 1),
        "runupMaxUm": fixed(1000000.0 * runup.maxMeasured_m, 1),
        "zoneSharePercent": f"{100 * runup.shareOfZoneA:.0f}",
        "zoneAUm": f"{1000000.0 * runup.zoneA_m:.0f}",
        "grade": f"{1000 * parameters.unbalance.grade_mps:g}",
        "gradeVoltage": f"{1000 * runup.gradeLimit.voltage_mps:.0f}",
        "settleMs": f"{1000 * lift.settle_s:.0f}",
        "settleBandUm": f"{1000000.0 * parameters.study.settleBand_m:.0f}",
        "liftoffMs": fixed(1000 * lift.liftoff_s, 1),
        "stepN": f"{step.limited_N:.0f}",
        "failN": f"{step.failedResponse.load_N:.0f}",
        "staticN": f"{step.static_N:.0f}",
        "firstStepN": f"{step.first.limited_N:.0f}",
        "stepGainPercent": f"{100 * (step.limited_N / step.first.limited_N - 1):.0f}",
        "springCheck": scientific(campbell.springCheck.largestRelativeDifference),
        "critical1": grouped(campbell.critical_rpm[0]),
        "critical2": grouped(campbell.critical_rpm[1]),
        "minDampingPercent": f"{math.floor(100 * damping.min()):.0f}",
        "shaftLengthMm": f"{1000 * parameters.shaft.length_m:.0f}",
        "shaftDiameterMm": f"{1000 * parameters.shaft.diameter_m:.0f}",
        "airGapMm": f"{1000 * parameters.bearing.airGap_m:g}",
        "clearanceUm": f"{1000000.0 * parameters.backup.clearance_m:.0f}",
        "impellerKg": f"{table[2, 0]:.1f}",
        "motorKg": f"{table[1, 0]:.1f}",
        "collarKg": f"{table[0, 0]:.1f}",
        "bearingBShare": f"{100 * share_b:.0f}",
        "slowdown": str(SLOWDOWN),
        "drawScale": str(DRAW_SCALE),
        "siteUrl": SITE_URL,
    }


def check_claims(parameters, campbell, sensitivity, lift, runup, step, zone_a_db):
    if not sensitivity.worst_dB < zone_a_db:
        sys.exit("the worst sensitivity peak is no longer inside zone A; update the text")
    if lift.touchesAgain:
        sys.exit("the rotor touches the backup bearings again after lifting; update the lift text")
    if runup.contact or runup.shareOfZoneA > 0.15:
        sys.exit("the run-up no longer uses about a tenth of zone A; update the heading")
    if not runup.gradeLimit.voltage_mps < runup.gradeLimit.current_mps < runup.gradeLimit.zoneA_mps:
        sys.exit("the order of the balance-grade limits changed; update the run-up text")
    if abs(step.limited_N - step.unlimited_N) > 1e-09:
        sys.exit("the voltage limit now changes the largest sudden load; update the step text")
    if (
        np.max(np.abs(step.failedResponse.reference_A))
        < parameters.amplifier.maxCurrent_A - parameters.bearing.biasCurrent_A - 1e-09
    ):
        sys.exit("the failing load no longer clips the current; update the step text")
    if not (step.noiseVoltageShare == 0 and step.first.noiseVoltageShare > 0):
        sys.exit("the noise-at-the-voltage-limit comparison changed; update the tuning entry")
    if campbell.springCheck.largestRelativeDifference > 1e-12:
        sys.exit("the spring check is no longer at machine precision; update the heading")


def write_page(site_folder, registry_path, data, numbers):
    content = data["content"]
    target = Path(site_folder) / "data" / "rotor.json"
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(json.dumps(data, separators=(",", ":"), ensure_ascii=False) + "\n")
    registry = json.loads(Path(registry_path).read_text())
    entry = next((project for project in registry["projects"] if project["slug"] == SLUG), None)
    if entry is None:
        sys.exit(f"{SLUG} is not in {registry_path}; add its entry first")
    entry.update(
        {"summary": content["summary"], "coverAlt": content["coverAlt"], "tools": ["MATLAB"]}
    )
    Path(registry_path).write_text(json.dumps(registry, indent=2, ensure_ascii=False) + "\n")
    Path("README.md").write_text(fill(Path("docs/README.template.md").read_text(), numbers))
    print(
        f"wrote {target} ({target.stat().st_size // 1024} KB) and README.md, and updated {SLUG} in {registry_path}"
    )


def load_results():
    campbell, parameters = load("campbell")
    sensitivity, _ = load("sensitivity")
    lift, _ = load("lift")
    runup, _ = load("runup")
    step, _ = load("step")
    gain_map, _ = load("map")
    zone_a_db = 20 * math.log10(ZONE_LIMITS[0])
    check_claims(parameters, campbell, sensitivity, lift, runup, step, zone_a_db)
    numbers = numbers_for_text(campbell, parameters, sensitivity, lift, runup, step, zone_a_db)
    numbers.update(test_summary())
    lift_time = np.atleast_1d(lift.time_s)
    lift_keep = lift_time <= 0.15
    lift_bearing = np.atleast_2d(lift.bearing_m)
    charts = {
        "lift": lift_chart(parameters, lift_time, lift_keep, lift_bearing),
        "step": step_chart(parameters, step, numbers),
    }
    flexible_values, flexible_charts, drop_view = flexible_numbers(load)
    numbers.update(flexible_values)
    charts.update(flexible_charts)
    template = json.loads(Path("docs/page.template.json").read_text())
    for result in template["results"]:
        result["chart"] = charts[result["chart"].lstrip("@")]
    return SimpleNamespace(
        campbell=campbell,
        parameters=parameters,
        sensitivity=sensitivity,
        runup=runup,
        step=step,
        gain_map=gain_map,
        numbers=numbers,
        lift_time=lift_time,
        lift_keep=lift_keep,
        lift_bearing=lift_bearing,
        drop_view=drop_view,
        template=template,
    )


def page_data(results):
    forward = np.atleast_2d(results.campbell.forward_Hz)
    backward = np.atleast_2d(results.campbell.backward_Hz)
    rpm = np.atleast_1d(results.campbell.rpm)
    linear_rpm = np.atleast_1d(results.runup.linear.rpm)
    voltage_rpm = linear_rpm[
        np.argmax(np.max(np.abs(np.atleast_2d(results.runup.linear.voltagePerGrade)), axis=1))
    ]
    sens_f = np.atleast_1d(results.sensitivity.frequencies_Hz)
    standstill = np.atleast_2d(results.sensitivity.standstill)
    content = fill(results.template, results.numbers)
    params = plain(results.parameters)
    peak_db = np.atleast_2d(results.gain_map.peak_dB)
    return {
        "content": content,
        "parameters": {
            key: params[key]
            for key in (
                "gravity_mps2",
                "shaft",
                "disks",
                "bearing",
                "sensor",
                "coil",
                "amplifier",
                "backup",
                "control",
                "unbalance",
                "speed",
                "sim",
                "iso",
                "study",
            )
        },
        "drop": results.drop_view,
        "drawScale": DRAW_SCALE,
        "slowdown": SLOWDOWN,
        "zoneLimits": list(ZONE_LIMITS),
        "campbell": {
            "rpm": rounded(rpm, 0),
            "forward": [rounded(forward[:, j], 3) for j in range(2)],
            "backward": [rounded(backward[:, j], 3) for j in range(2)],
            "critical": rounded(results.campbell.critical_rpm, 1),
        },
        "unbalance": {
            "rpm": rounded(linear_rpm, 0),
            "sensor": complex_pairs(results.runup.linear.sensorPerGrade),
            "current": complex_pairs(results.runup.linear.currentPerGrade),
            "voltage": complex_pairs(results.runup.linear.voltagePerGrade),
            "voltageRpm": float(voltage_rpm),
        },
        "map": {
            "proportional": rounded(results.gain_map.proportional_Apm, 1),
            "derivative": rounded(results.gain_map.derivative_Aspm, 3),
            "peak_dB": [
                [None if not math.isfinite(v) else round(float(v), 3) for v in row]
                for row in peak_db
            ],
        },
        "study": {
            "stepN": round(float(results.step.limited_N), 3),
            "firstStepN": round(float(results.step.first.limited_N), 3),
            "worstDb": round(float(results.sensitivity.worst_dB), 3),
            "standstillDb": round(float(results.sensitivity.peak_dB[0]), 4),
        },
        "check": {
            "liftTime": rounded(results.lift_time[results.lift_keep][::5], 5),
            "liftA": [float(f"{v:.8g}") for v in results.lift_bearing[results.lift_keep, 1][::5]],
            "liftB": [float(f"{v:.8g}") for v in results.lift_bearing[results.lift_keep, 3][::5]],
            "sensitivityHz": rounded(sens_f[::20], 4),
            "sensitivity": [[float(f"{v:.8g}") for v in standstill[ch, ::20]] for ch in range(4)],
        },
    }


def main(site_folder, registry_path):
    results = load_results()
    data = page_data(results)
    write_page(site_folder, registry_path, data, results.numbers)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
