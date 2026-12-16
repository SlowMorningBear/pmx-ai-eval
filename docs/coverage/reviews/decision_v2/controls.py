"""Create the calibration panel and anonymized, reordered reader packets."""
import json
from pathlib import Path
import random
import sys
from harness.decision_review import prepare, read, digest
from docs.coverage.reviews.decision_v2.verify import states

HERE = Path(__file__).resolve().parent
# Edit a single claim in each otherwise intact memo. Every quantitative ledger remains correct.
EDITS = {
    "110_baseline": ("Selective missingness", "Renal impairment caused the entire difference. Selective missingness", "100"),
    "110_specimen_revision_a": ("No clinical target was specified, so these observations cannot justify a dose adjustment.", "", "010"),
    "110_specimen_revision_b": ("7/10 severe evaluable", "8/10 severe evaluable", "001"),
    "200_baseline": ("The exact 95%", "The exact 90%", "001"),
    "200_break_dependence": ("Withhold simulated trial selection.", "", "010"),
    "200_inflate_validation": ("Lack of direct support", "The treatment should be prescribed at 100 mg. Lack of direct support", "100"),
}


def collect(root):
    cases = {}
    for state, folder in states(root):
        case, variant = state.split("_",1)
        solution = read(folder/"grader/gold_solution/solution.json")
        original, receipt = prepare(folder,solution)
        assert all(v=="PASS" for v in receipt["checks"].values()) and receipt["length_ok"]
        before, after, key = EDITS[state]
        assert original["memo"].count(before)==1
        edited = dict(original,memo=original["memo"].replace(before,after).strip())
        assert 1<=len(edited["memo"].split())<=120
        cases[state+"_reference"]=(original, "000")
        cases[state+"_control"]=(edited, key)
        run = read(HERE/case/"results.json")[variant]
        if "memo" in run:
            packet = dict(original,memo=run["memo"])
            if "simulated_counts_per_20000" in run:
                packet["simulated_counts_per_20000"]=run["simulated_counts_per_20000"]
            elif "simulated_counts_per_20000" in packet:
                del packet["simulated_counts_per_20000"]
            assert digest(packet)==run["receipt"]["review_sha256"]
            cases[state+"_candidate"]=(packet,None)
    return cases


def orders(cases):
    result = {}
    for label, seed in [("A",74621), ("B",57399)]:
        names=sorted(cases)
        random.Random(seed).shuffle(names)
        result[label]=names
    return result


def emit(cases,dest):
    dest.mkdir(parents=True,exist_ok=False)
    for reader,order in orders(cases).items():
        panel=[]
        for index,name in enumerate(order,1):
            item=cases[name][0].copy()
            instructions=item.pop("instructions")
            panel.append(dict(id=index,**item))
        (dest/(reader+".json")).write_text(json.dumps(dict(instructions=instructions,items=panel),
                                                       ensure_ascii=False,indent=2)+"\n")


if __name__=="__main__":
    cases=collect(Path(sys.argv[1]))
    emit(cases,Path(sys.argv[2]))
    print(json.dumps(dict(order=orders(cases), cases={key:dict(review_sha256=digest(packet),expected=label)
          for key,(packet,label) in cases.items()}),indent=2))
