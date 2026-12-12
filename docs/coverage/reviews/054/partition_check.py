"""Exercise the actual public exporter with deterministic sentinel records."""
import csv
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from harness.scorers.regulatory_grader import copy_public_inputs

HERE = Path(__file__).resolve().parent


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def dry_run(directory):
    task = directory/"task"
    source = task/"data/repeat_pk"
    source.mkdir(parents=True)
    private = task/"grader/validation"
    private.mkdir(parents=True)
    with (HERE/"enrollment.csv").open() as stream:
        manifest = list(csv.DictReader(stream))
    forecast = []
    calibration = []
    for person in manifest:
        hours = [0.5, 2, 6, 12, 22] if person["intensity"] == "rich" else [2, 22]
        for day in (1, 7, 14):
            day_hours = ([2 if person["day7"] == "early" else 22]
                         if len(hours) == 2 and day == 7 else hours)
            for h in day_hours:
                key = f"{person['subject']}-D{day}-H{h}"
                if person["partition"] == "validation":
                    forecast.append(key)
                else:
                    calibration.append(key)
    assert len(set(forecast)) == 360 and len(set(calibration)) == 720
    assert not set(forecast).intersection(calibration)
    (source/"schedule.json").write_text(json.dumps(forecast))
    (source/"observed.json").write_text(json.dumps(dict.fromkeys(calibration, "CALIBRATION")))
    sentinel = private/"outcomes.json"
    snapshots = []
    losses = []
    for i, observed in enumerate([3., 8.]):
        sentinel.write_text(json.dumps(dict.fromkeys(forecast, observed)))
        exported = directory/f"export{i}"
        exported.mkdir()
        copy_public_inputs(task, exported)
        files = {str(p.relative_to(exported)): digest(p) for p in exported.rglob("*") if p.is_file()}
        assert set(files) == {"data/repeat_pk/schedule.json", "data/repeat_pk/observed.json"}
        public = exported/"data/repeat_pk"
        keys = json.loads((public/"schedule.json").read_bytes())
        assert not set(json.loads((public/"observed.json").read_bytes())).intersection(keys)
        # Freeze a stand-in prediction file before the trusted evaluator opens outcomes.
        frozen = directory/f"frozen{i}.json"
        frozen.write_text(json.dumps(dict.fromkeys(keys, 4.)))
        snapshots.append((files, digest(frozen)))
        prediction = json.loads(frozen.read_bytes())
        actual = json.loads(sentinel.read_bytes())
        assert prediction.keys() == actual.keys()
        losses.append(sum((prediction[k]-y)**2 for k, y in actual.items())/len(actual))
    assert snapshots[0] == snapshots[1] and losses == [1., 16.]
    return dict(calibration=len(calibration), validation=len(forecast), public_files=snapshots[0][0],
                forecast_digest=snapshots[0][1], sentinel_mse=losses)


if __name__ == "__main__":
    with TemporaryDirectory() as tmp:
        print(json.dumps(dry_run(Path(tmp)), indent=2))
