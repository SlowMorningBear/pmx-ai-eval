"""Package the blinded observed records and the six scored meal outputs."""
from hashlib import sha256
import json
from pathlib import Path
import shutil

MEAL_REVIEW = Path(__file__).resolve().parents[1]/"docs/coverage/reviews/meal"


def meal_sections():
    def section(keys, dim, weight, strings="", counts="", flags="", numbers="", optional="", exact=False):
        fields = {k:{"type":"string"} for k in strings.split()}
        fields.update({k:{"type":"integer","minimum":0} for k in counts.split()})
        fields.update({k:{"type":"boolean"} for k in flags.split()})
        fields.update({k:{"type":"number"} for k in numbers.split()})
        fields.update({k:{"type":["number","null"]} for k in optional.split()})
        tol = {k:5e-7 if k in {"rate","estimate","se","ratio","lower","upper","log_ratio"} else 5e-5
               for k in (numbers+" "+optional).split() if k not in ("lead_s","duration_s","Tmax")}
        return dict(keys=keys.split(), dimension=dim, weight=weight, exact=exact,
                    properties=fields, absolute_tolerance=tol,
                    instructions="Use the distinct M113 study and the table rules in docs/meal.md.")
    result = {
        "meal_periods": section("dose_id", "analysis_population", 3,
            "subject dose_id sequence condition assignment_id meal_id reason", "period", "eligible",
            optional="lead_s duration_s"),
        "meal_pk": section("dose_id", "calculation", 3, "dose_id tail", flags="common_window",
            optional="AUClast Cmax Tmax rate adj_r2 fraction half_life AUCinf CL_F Vz_F"),
        "meal_pairs": section("subject endpoint", "analysis_population", 3,
            "subject endpoint sequence reason", flags="included", optional="log_ratio", exact=True),
        "meal_summary": section("condition endpoint", "calculation", 2, "condition endpoint", "n",
            optional="min max mean median sd cv_pct"),
        "meal_effects": section("endpoint", "calculation", 4, "endpoint", "n FC CF",
            optional="estimate se ratio lower upper", exact=True),
        "meal_decision": section("direction", "diagnostics", 4, "direction joint clinical", exact=True),
    }
    result["meal_effects"]["properties"].update(
        df={"type":["integer","null"]}, contained={"type":["boolean","null"]})
    return result


def install_meal(target):
    data = target/"data/meal"
    data.mkdir(exist_ok=True)
    draw = MEAL_REVIEW/"draw1"
    names = [name+".csv" for name in ("assignment","dose","meal","samples","adjudication")]
    digests = {k:v for v,k in (line.split() for line in (draw/"SHA256SUMS").read_text().splitlines())}
    if set(p.name for p in data.iterdir())-set(names):
        raise ValueError("Unexpected meal study file")
    for name in names:
        if sha256((draw/name).read_bytes()).hexdigest() != digests[name]:
            raise ValueError(name)
        shutil.copyfile(draw/name, data/name)
    shutil.copyfile(MEAL_REVIEW/"meal.md",target/"docs/meal.md")
    cfg = dict(version="meal_113_v1", sources=names, sequence={"F":"FED","C":"FASTED"},
               formulation="IR-A", mg=100, min_washout_h=120, min_fast_h=10, lead_s=[1500,2100],
               max_duration_s=1800, water_ml=240, min_postdose_fast_h=4, tail_h=[24,32,40,48],
               min_adj_r2=.90, max_fraction=.20, window_h=48, direction="FED/FASTED",
               min_per_sequence=2, confidence=.90, interval_limits=[.80,1.25],
               joint_endpoints=["AUCinf","Cmax"], period_conditions=["FED","FASTED"])
    (target/"docs/meal.json").write_text(json.dumps(cfg,indent=2)+"\n")
    meta = target/"task.yaml"
    if "meal_substudy:" not in meta.read_text():
        meta.write_text(meta.read_text().replace("- docs/protocol_summary.md",
            "- docs/protocol_summary.md\n- docs/meal.json\n- docs/meal.md").rstrip()+"\nmeal_substudy: meal_113_v1\n")
