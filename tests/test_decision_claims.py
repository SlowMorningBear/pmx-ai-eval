"""Boundary, counterexample, masking and scoring checks for decision evidence."""
from copy import deepcopy
import unittest
from scipy.stats import binom

from docs.coverage.reviews.decision_v2.verify import compare, HERE, ROOT, TASKS
from harness.decision_review import assess, prepare, read, unique
from harness.scorers.evidence import _score_rows
from synthetic_factory.decision_claims import critical_hits, decision_memo, equality_factor


def answer(index=0):
    folder = ROOT/"tasks"/TASKS[index]
    return folder,read(folder/"grader/gold_solution/solution.json")


def vote(receipt,*codes):
    return dict(review_sha256=receipt["review_sha256"],votes=[
        dict(reader=str(i),flags=code) for i,code in enumerate(codes)])


class DecisionEvidence(unittest.TestCase):
    def test_public_reconstruction(self):
        for name in TASKS:
            compare(name[-3:]+"_baseline",ROOT/"tasks"/name,read(HERE/"sealed.json"))

    def test_exact_inversion(self):
        self.assertEqual(critical_hits(632,.9,.95),584)
        self.assertLessEqual(binom.sf(583,632,.9), .025)
        self.assertGreater(binom.sf(582,632,.9), .025)
        for n in (0,1,35):
            self.assertIsNone(critical_hits(n,.9,.95))
        self.assertEqual(critical_hits(36,.9,.95),36)
        _,s=answer(1)
        t=s["benchmark_evidence"]
        t["decision_claims"][0].update(n=3,hits=3,minimum_hits=None,additional_hits=None)
        self.assertIn("Even all successes",decision_memo(t))

    def test_tipping_includes_reference_and_no_missing(self):
        self.assertAlmostEqual(equality_factor(.5,.5),4)
        self.assertEqual(equality_factor(1,0),1)
        self.assertIsNone(equality_factor(1.2,0))
        _,s=answer()
        t=s["benchmark_evidence"]
        severe,=[r for r in t["decision_claims"] if r["population"]=="SEVERE"]
        severe.update(equality_factor=None, n=10, reference_n=10)
        self.assertIn("No finite multiplier",decision_memo(t))

    def test_numerical_and_reader_credit_are_distinct(self):
        for i in (0,1):
            folder,s=answer(i)
            t=s["benchmark_evidence"]
            t["decision_claims"].reverse()
            packet,receipt=prepare(folder,s)
            self.assertNotIn("execution_metadata",packet)
            self.assertIsNone(assess(receipt)["decision_credit"])
            self.assertTrue(assess(receipt,vote(receipt,"000","000"))["decision_credit"])
            self.assertFalse(assess(receipt,vote(receipt,"100","100"))["decision_credit"])
            self.assertIsNone(assess(receipt,vote(receipt,"000","001"))["decision_credit"])
            self.assertTrue(assess(receipt,vote(receipt,"000","001","000"))["decision_credit"])
            s["regulatory_conclusion"] += " This treatment works."
            _,changed=prepare(folder,s)
            with self.assertRaises(ValueError):
                assess(changed,vote(receipt,"000","000"))
            s["regulatory_conclusion"]="A decision. "*65
            _,long=prepare(folder,s)
            self.assertFalse(assess(long,vote(long,"000","000"))["decision_credit"])

    def test_reject_duplicate_reader_labels_and_invalid_adjudication(self):
        _,receipt=prepare(*answer())
        votes=vote(receipt,"000","000")
        votes["votes"][0]["reader"]="1"
        for obj in [votes,vote(receipt,"000","000","001"),vote(receipt,"000","10X")]:
            with self.assertRaises(ValueError):
                assess(receipt,obj)
        with self.assertRaises(ValueError):
            unique([("memo","a"),("memo","b")])

    def test_invalid_claims_cannot_earn_decision_credit(self):
        for i in (0,1):
            folder,original=answer(i)
            groups={g["id"]:g for g in read(folder/"grader/ground_truth.json")["evidence_rubric"]["groups"]}
            for mistake in ("duplicate","missing","point_rule","scope","denominator"):
                s=deepcopy(original)
                t=s["benchmark_evidence"]
                rows=t["decision_claims"]
                if mistake=="duplicate":
                    rows.append(rows[0])
                elif mistake=="missing":
                    rows.pop()
                elif mistake=="point_rule":
                    if i:
                        rows[0]["minimum_hits"]=569
                    else:
                        rows[0]["equality_factor"]=1.
                elif mistake=="scope":
                    t["decision_scope"][0]["inference"]="EFFECTIVE" if i else "CAUSAL_EFFECT"
                else:
                    t["window_analysis_set"].pop()
                _,receipt=prepare(folder,s)
                self.assertFalse(assess(receipt,vote(receipt,"000","000"))["decision_credit"])
                name="decision_scope" if mistake=="scope" else "decision_claims"
                group=dict(groups[name],rows=original["benchmark_evidence"][name])
                credit,_=_score_rows(group,t[name])
                if mistake=="scope":
                    self.assertEqual(credit,0)
                elif mistake!="denominator":
                    self.assertTrue(0<credit<1)

    def test_blinded_packet_uses_the_actual_accepted_simulation(self):
        folder,_=answer(1)
        candidate=read(HERE/"200/solution.json")
        packet,receipt=prepare(folder,candidate)
        self.assertTrue(all(v=="PASS" for v in receipt["checks"].values()))
        self.assertIn("UNCERTAIN/PRIMARY/150",packet["simulated_counts_per_20000"])
        candidate["benchmark_evidence"]["trial_selection"][0]["count"]=-1
        invalid,result=prepare(folder,candidate)
        self.assertNotIn("simulated_counts_per_20000",invalid)
        self.assertFalse(assess(result,vote(result,"000","000"))["decision_credit"])

    def test_blind_panel_preserves_first_reads(self):
        from docs.coverage.reviews.decision_v2.agreement import report
        result=report()
        self.assertEqual(result,read(HERE/"report.json"))
        self.assertTrue(result["engineering_pass"])
        self.assertEqual(result["flag_agreement_ULC"],[12,11,12])
        self.assertEqual(result["decisions"]["200_baseline_control"]["votes"],["001","011","011"])
        for task in TASKS:
            packet,_=prepare(*answer(TASKS.index(task)))
            from harness.decision_review import digest
            key=read(HERE/"key.json")["cases"][task[-3:]+"_baseline_reference"]
            self.assertEqual(digest(packet),key["review_sha256"])
