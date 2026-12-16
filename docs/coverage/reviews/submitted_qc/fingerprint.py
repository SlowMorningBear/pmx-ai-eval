from harness.regression import suite_fingerprint
from pathlib import Path
root = Path.cwd()
names=sorted(p.parent.name for p in Path('tasks').glob('*/task.yaml'))
assert len(names)==200
print(suite_fingerprint(root,names))
