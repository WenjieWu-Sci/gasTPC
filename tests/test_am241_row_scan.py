"""Focused checks: run from the repository root with unittest discover."""
import json
import unittest

import numpy as np
import pandas as pd

from studies.energy_resolution.am241 import analyze_row_scan as a
from studies.energy_resolution.am241 import run_row_scan as r


class RowScan(unittest.TestCase):
    def test_geometric_veto(self):
        scan = json.loads((r.HERE/'row-scan.json').read_text())
        (x,y), phi, veto = r.geometry(scan)
        self.assertEqual(len(veto),18)
        self.assertIn('ADC5-IN1',veto)
        self.assertTrue(set(veto).isdisjoint(scan['signal']))
        self.assertAlmostEqual(x,-37.398,3)
        self.assertAlmostEqual(y,23.206,3)
        self.assertAlmostEqual(phi,-60,2)

    def test_named_channel_order_includes_last_pad_and_excludes_outside(self):
        names=[f'pad-{i}' for i in range(98)]
        raw=np.zeros((2,4,99),dtype=int)
        raw[0,1,[0,1,98]]=[500,200,50]
        raw[1,0,0]=10000
        pads,outside=a.named_charge(raw,names)
        np.testing.assert_array_equal(outside,[500,10000])
        np.testing.assert_array_equal(pads[:,[0,-1]],[[200,50],[0,0]])
        np.testing.assert_array_equal(pads.sum(1)+outside,raw.sum((1,2)))
        m,v,_=a.classify(pads,np.zeros_like(pads),0,[0],[97],5)
        np.testing.assert_array_equal(m,[1,0])
        np.testing.assert_array_equal(v,[True,False])

    def test_low_energy_peak_is_not_reported_as_alpha(self):
        rng=np.random.default_rng(0)
        low=rng.normal(75,12,1000)
        self.assertIsNone(a.fit_peak(low))
        fit=a.fit_peak(np.concatenate((low,rng.normal(5350,14,700))))
        self.assertIsNotNone(fit)
        self.assertAlmostEqual(fit[0][1],5350,delta=3)

    def test_noise_changes_threshold_and_veto(self):
        q = np.array([[500,501,500],[501,0,480],[0,0,0]])
        z = np.array([[0,0,0],[0,0,.25],[0,0,0.]])
        m,v,e=a.classify(q,z,100,[0,1],[2],5)
        np.testing.assert_array_equal(m,[1,1,0])
        np.testing.assert_array_equal(v,[0,1,0])
        np.testing.assert_allclose(e,np.array([501,501,0])*a.W/1000)
        self.assertFalse(a.classify(q,z,100,[0,1],[2],5,'truth')[1].any())
        self.assertFalse(a.classify(q[2:],z[2:],0,[0,1],[2],5)[1].any())

    def test_path_angle_and_exit(self):
        square=lambda x:dict(vertices_mm=[[x,-1],[x+1,-1],[x+1,1],[x,1]])
        ev=pd.DataFrame({'x_mm':[.5,.5],'y_mm':[0,0]},index=pd.Index([1,2],name='event_id'))
        step=pd.DataFrame([[1,.5,0,1.5,.5,1,0],[2,.5,0,2.5,0,0,1]],
                          columns=['event_id','x0_mm','y0_mm','x1_mm','y1_mm','stopped','exited'])
        t=a.trajectories(ev,step,0,[square(0),square(1)])
        self.assertAlmostEqual(t.angle_deg[1],26.565,3)
        self.assertTrue(t.along_row[1])
        self.assertTrue(np.isnan(t.angle_deg[2]))
        self.assertFalse(t.along_row[2])
        self.assertAlmostEqual(t.off_row_mm[2],.5)
