"""Independent checks of ties, weighted resampling, and training-only priors."""
import itertools
import unittest
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score
from compare_issue_01_baselines import Ranking, baseline_scores, number


class BaselineChecks(unittest.TestCase):
    def test_tie_expectation_by_enumeration(self):
        y=np.array([1,0,1,0,0]); scores=[3,2,2,2,1]
        r=Ranking(scores,y)
        for k in range(1,6):
            counts=[y[[0,*p,4]][:k].sum() for p in itertools.permutations([1,2,3])]
            self.assertTrue(np.allclose(r.at(np.ones(5),k),(np.mean(counts),min(counts),max(counts)),atol=1e-12))

    def test_weighted_auc_and_counts_match_expansion(self):
        rng=np.random.default_rng(11)
        for _ in range(20):
            scores=rng.integers(0,5,20); y=rng.integers(0,2,20); w=rng.integers(0,4,20)
            ix=np.repeat(np.arange(20),w)
            r=Ranking(scores,y); expanded=Ranking(scores[ix],y[ix])
            self.assertAlmostEqual(r.auc(w),roc_auc_score(y,scores,sample_weight=w),places=13)
            for k in [1,5,len(ix)]: self.assertTrue(np.allclose(r.at(w,k),expanded.at(np.ones(len(ix)),k)))

    def test_missing_af_last_both_directions(self):
        for direction in ['high','low']:
            r=Ranking([np.nan,-.1,-.2],[1,0,1],direction,True)
            self.assertEqual(r.order[-1],0)

    def test_priors_use_training_labels_only(self):
        train=pd.DataFrame({'variant_id':['a','b','c','d'],'gene':['A','A','B','B'],
            'consequence':['missense_variant']*4,'y':[1,0,1,1],'af':[.001,.1,.001,.002],
            'af_missing':[0.]*4,'logaf':[-3,-1,-3,-2.7]})
        test=pd.DataFrame({'variant_id':['e','f'],'gene':['A','NEW'],'consequence':['missense_variant']*2,
            'severity':[2,2],'af':[.01,.1],'af_missing':[0.,0.],'logaf':[-2,-1],'y':[0,1]})
        test['primary_gene']=test.gene
        a,_=baseline_scores(train,test,np.ones(4))
        b,_=baseline_scores(train,test.assign(y=[1,0]),np.ones(4))
        for key in a:self.assertTrue(np.array_equal(a[key],b[key],equal_nan=True),key)
        self.assertTrue(np.allclose(a['gene_prior'],[.5,4/6]))
        self.assertTrue(np.allclose(a['gene_consequence_prior'],[.5,4/6]))

    def test_score_parser(self):
        self.assertEqual(number('0.1;.;0.8'),.8)
        self.assertTrue(np.isnan(number('not_scored')))


if __name__=='__main__':unittest.main()
