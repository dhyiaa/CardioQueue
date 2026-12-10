"""Verify curve integration helpers against exact integer-rank calculations."""
import unittest
import numpy as np
from compare_issue_01_baselines import Ranking
from analyze_issue_01_followup import curve,target_budget


class FollowupChecks(unittest.TestCase):
    def test_vector_curve_matches_rank_counts(self):
        s=np.array([2,2,1,1,0]);y=np.array([1,0,1,0,1]);w=np.array([1,2,0,3,2])
        r=Ranking(s,y);n=w.sum();k=np.arange(1,n+1)
        self.assertTrue(np.allclose(curve(r,w,k/n),[r.at(w,int(v))[0] for v in k]))

    def test_minimum_expected_budget(self):
        r=Ranking([2,2,1,1,0],[1,0,1,0,1]);w=np.ones(5)
        for frac in [.25,.5,.8]:
            budget=target_budget(r,w,frac);target=np.ceil(frac*3)
            self.assertGreaterEqual(r.at(w,int(budget))[0],target)
            if budget>1:self.assertLess(r.at(w,int(budget)-1)[0],target)


if __name__=='__main__':unittest.main()
