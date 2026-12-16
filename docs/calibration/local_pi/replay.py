"""Verify archived first submissions. Run from an isolated checkout after inspecting candidate code."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from harness.manual_suite import ROOT, init_task_workspace, grade_workspace
from harness.regression import suite_fingerprint

HERE = Path(__file__).resolve().parent


def replay():
    lock = json.loads((HERE / 'panel_lock.json').read_text())
    names = json.loads((HERE / lock['selection']).read_text())['task_ids']
    if suite_fingerprint(ROOT, names) != lock['fingerprint']:
        raise ValueError('Different benchmark. Use the locked task snapshot.')
    records = []
    for effort in lock['efforts']:
        for name in names:
            hashes = {}
            with TemporaryDirectory() as tmp:
                work = Path(tmp) / name
                init_task_workspace(name, work, repo_root=ROOT)
                source = HERE / 'attempts' / effort / name
                for item in sorted(source.iterdir()):
                    data = item.read_bytes()
                    target = item.name
                    if item.suffix == '.gz':
                        data = gzip.decompress(data)
                        target = item.stem
                    hashes[target] = sha256(data).hexdigest()
                    (work / target).write_bytes(data)
                result = grade_workspace(ROOT / 'tasks' / name, work, execute_script=True, rubric_version=3)
            details = result['details']
            record = dict(task=name, effort=effort, score=result['final_score'],
                          replay=details.get('replay_status'), gates=result['hard_gates_triggered'],
                          failures=result['failure_classes'], dimensions=result.get('dimension_scores'),
                          issues={key: val['status'] for key, val in details.get('evidence_checks', {}).items()
                                  if val['status'] in {'FAIL', 'PARTIAL', 'MISSING'}},
                          sha256=hashes)
            print(effort, name, record['score'], record['replay'], record['issues'], flush=True)
            records.append(record)
    return records


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--execute-script', action='store_true', required=True)
    cli.add_argument('--save-as', type=Path)
    args = cli.parse_args()
    results = replay()
    if args.save_as:
        with args.save_as.open('x') as stream:
            json.dump(results, stream, indent=2)
            stream.write('\n')
    elif results != json.loads((HERE / 'results.json').read_text()):
        raise ValueError('Replays differ from archive. Inspect a separate --save-as file.')
