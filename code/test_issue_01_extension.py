"""Independent checks of conditional-selection weights and multiplicity control."""
import itertools
import unittest
import numpy as np
from complete_issue_01_analyses import selection_weights,holm


class ExtensionChecks(unittest.TestCase):
    def test_boundary_ties(self):
        self.assertTrue(np.allclose(selection_weights([3,2,2,1],2,'high'),[1,.5,.5,0]))
        self.assertTrue(np.allclose(selection_weights([3,2,2,1],2,'low'),[0,.5,.5,1]))

    def test_conditional_null_mean_by_enumeration(self):
        outcomes=np.array([1,0,1,0]);weights=np.array([1,.5,.5,0])
        groups=[np.array([0,1]),np.array([2,3])]
        expected=sum(weights[ix].sum()*outcomes[ix].mean() for ix in groups)
        values=[]
        for a,b in itertools.product(itertools.permutations(outcomes[:2]),itertools.permutations(outcomes[2:])):
            values.append(np.dot(weights,np.r_[a,b]))
        self.assertEqual(expected,np.mean(values))

    def test_holm(self):
        self.assertTrue(np.allclose(holm([.01,.04,.03]),[.03,.06,.06]))
        self.assertTrue(np.allclose(holm([1/5001]*8),[8/5001]*8))


if __name__=='__main__':unittest.main()
