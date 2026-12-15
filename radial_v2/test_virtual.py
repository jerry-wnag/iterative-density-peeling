"""Run with python -m unittest -v test_virtual."""
import csv
import inspect
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
import numpy as np
import baseline as B
import radial_virtual as V

def rings(holes=(),center=0.,warp=False,reverse=False):
    t=np.tile((np.arange(192)+0.5)/192,5)
    y=np.repeat(np.arange(1,6),192)
    r=y*.66
    if warp:
        r+=.25*np.sin(t*4*np.pi)+.11*np.cos(t*6*np.pi)
    keep=~(np.isin(y,holes)&(abs((t-center+.5)%1-.5)<.09))
    if reverse:t=(-t)%1
    return t[keep],r[keep],y[keep]

class TestVirtual(unittest.TestCase):
    def check(self,holes,center=0.,warp=False,reverse=False):
        t,r,y=rings(holes,center,warp,reverse)
        q=V.fit_polar(t,r)
        self.assertEqual(len(q.labels),len(y))
        np.testing.assert_array_equal(q.layers,y)
        np.testing.assert_array_equal(q.labels,y)
        for num,(ids,z) in enumerate([(np.arange(len(y)),q.first),(q.remaining,q.second)]):
            self.assertEqual(z.shape,(len(ids),16))
            for side,layer in enumerate(((1,5),(2,4))[num]):
                slots=q.slots[num,side]
                self.assertEqual(slots.any(),layer in holes)
                # Independently check every protected 32-sector window on each shifted grid.
                for start in np.flatnonzero(slots):
                    m=(t[ids]-start/1024)%1<1/32
                    self.assertFalse(np.any(y[ids][m]==layer))
                    self.assertFalse(np.any(z[m,(-start)%16]==(-1 if side==0 else 1)))
        return q

    def test_unbroken(self):self.check(())
    def test_inner(self):self.check((1,),.27)
    def test_outer(self):self.check((5,),.32)
    def test_symmetric_seam(self):self.check((1,5))
    def test_second(self):self.check((2,4),.55)
    def test_two_rounds(self):self.check((1,2,4,5),.18)
    def test_reverse_seam(self):self.check((2,5),.98,reverse=True)
    def test_curved(self):self.check((),warp=True)
    def test_later_stages(self):
        for name in ('map_back','calibrate','edge_distance'):
            self.assertEqual(inspect.getsource(getattr(B,name)),inspect.getsource(getattr(V,name)))
    def test_empty(self):
        z,s,e=V.phase_votes(np.array([]),np.array([]),True)
        self.assertFalse(s.any())
        self.assertEqual(z.shape,(0,16))
    def test_export(self):
        q=self.check((1,4),.45)
        with TemporaryDirectory() as d:
            V.export(d,np.arange(len(q.labels)),q)
            with (Path(d)/'virtual_slots.csv').open(encoding='utf-8-sig') as f:
                rows=list(csv.DictReader(f))
            self.assertEqual(len(rows),4096)
            self.assertEqual(sum(int(i['virtual']) for i in rows),q.slots.sum())
    def test_no_fabrication_when_whole_sector_empty(self):
        t,r,y=rings((1,2,3,4,5))
        ix,s,e=V.detect(t,r,V.EPS,False)
        self.assertFalse(s.any())
    def test_permutation(self):
        t,r,y=rings((1,4),.21)
        ix=np.random.default_rng(2026).permutation(len(t))
        q=V.fit_polar(t[ix],r[ix])
        np.testing.assert_array_equal(q.labels,y[ix])

if __name__=='__main__':unittest.main(verbosity=2)
