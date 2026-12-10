"""Statistical invariants for the simultaneous-band amendment."""
import unittest
import numpy as np
from audit_2020_evidence import simultaneous


class SimultaneousChecks(unittest.TestCase):
    def test_duplicate_correlated_contrast_does_not_widen_band(self):
        draws=np.random.default_rng(7).normal(2,.5,size=2000)
        lo,hi,c,n=simultaneous([2],draws[:,None])
        lo2,hi2,c2,n2=simultaneous([2,2],np.column_stack([draws,draws]))
        self.assertTrue(np.allclose(lo2,lo[0]))
        self.assertTrue(np.allclose(hi2,hi[0]))
        self.assertAlmostEqual(c,c2)
        self.assertEqual(n,n2)

    def test_sign_reversal_and_invalid_joint_samples(self):
        samples=np.random.default_rng(8).normal(size=(2000,3))
        lo,hi,_,_=simultaneous([0,0,0],samples)
        flipped_lo,flipped_hi,_,_=simultaneous([0,0,0],-samples)
        self.assertTrue(np.allclose(flipped_lo,-hi))
        self.assertTrue(np.allclose(flipped_hi,-lo))
        samples[:300,0]=np.nan
        with self.assertRaises(AssertionError):simultaneous([0,0,0],samples)


if __name__=='__main__':unittest.main()
