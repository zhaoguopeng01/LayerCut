import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path
import numpy as np
from scipy import ndimage as ndi

import layercut as lc


class Geometry(unittest.TestCase):
    def setUp(self):
        self.ct = np.full((9, 14, 17), 45, np.uint8)
        self.lab = np.zeros_like(self.ct)
        self.lab[:, 2:11, 3:13] = 1
        self.lab[:, 2, :9] = 2
        self.seed = np.zeros(self.ct.shape[1:], bool)
        self.seed[4:7, 6:9] = True
        self.spec = dict(index=4, start=2, stop=7)

    def test_no_mutation_seed_and_bounds(self):
        a,b,c = self.ct.copy(),self.lab.copy(),self.seed.copy()
        m = lc.suggest(a,b,c,**self.spec)
        for l,r in zip((a,b,c),(self.ct,self.lab,self.seed)):
            np.testing.assert_array_equal(l,r)
        np.testing.assert_array_equal(m[4],c)
        self.assertFalse(m[:2].any() or m[8:].any())
        self.assertTrue(m[3].any() and m[5].any())
        self.assertTrue((b[m] == 1).all())

    def test_do_not_cross_empty_slice(self):
        self.lab[5] = 0
        m = lc.suggest(self.ct,self.lab,self.seed,**self.spec)
        self.assertFalse(m[5:].any())

    def test_dark_empty_signal_and_bright_obstacle(self):
        self.ct[5] = 240
        m = lc.suggest(self.ct,self.lab,self.seed,**self.spec)
        self.assertFalse(m[5:].any())

    def test_bad_inputs(self):
        for ct,b,s in [(self.ct.astype(float),self.lab,self.seed),
                       (self.ct,self.lab[:4],self.seed),
                       (self.ct,self.lab,self.seed[:5]),
                       (self.ct,self.lab,self.seed.astype('u1')),
                       (self.ct,self.lab,np.zeros_like(self.seed)),
                       (self.ct,self.lab,np.ones_like(self.seed)),
                       (self.ct,self.lab+5,self.seed)]:
            with self.assertRaises(ValueError):
                lc.suggest(ct,b,s,**self.spec)
        for spec in [dict(start=-1),dict(stop=9),dict(index=1),dict(axis="q"),dict(start=2.)]:
            with self.assertRaises(ValueError):
                lc.suggest(self.ct,self.lab,self.seed,**(self.spec | spec))

    def test_axis_agreement(self):
        base = lc.suggest(self.ct,self.lab,self.seed,**self.spec)
        for dim,axis in enumerate("zyx"):
            actual = lc.suggest(np.moveaxis(self.ct,0,dim),np.moveaxis(self.lab,0,dim),
                                self.seed,axis=axis,**self.spec)
            np.testing.assert_array_equal(np.moveaxis(actual,dim,0),base)

    def test_marks_preserved_and_no_islands(self):
        marks = np.zeros_like(self.lab,bool)
        marks[[0,5,8]] = self.seed
        self.lab[2:4] = 2
        guess = lc.interpolate(self.ct,self.lab,marks)
        np.testing.assert_array_equal(guess[[0,5,8]],marks[[0,5,8]])
        self.assertFalse(guess[2:4].any())
        components,n = ndi.label(guess, np.ones((3,)*3))
        self.assertEqual(n,len(np.unique(components[marks])))
        for dim,axis in enumerate("zyx"):
            args=[np.moveaxis(a,0,dim) for a in (self.ct,self.lab,marks)]
            q = lc.interpolate(*args,axis=axis)
            np.testing.assert_array_equal(np.moveaxis(q,dim,0),guess)

    def test_distance_interpolation_and_shape(self):
        marks = np.zeros_like(self.lab,bool)
        marks[[1,7]] = self.seed
        m = lc.interpolate(self.ct,self.lab,marks,method="linear")
        self.assertTrue(np.all(m[1:8]==self.seed))
        self.assertFalse(m[[0,8]].any())
        with self.assertRaises(ValueError):
            lc.interpolate(self.ct,self.lab,marks,method="unavailable")

    def test_reject_sparse_errors(self):
        marks = np.zeros_like(self.lab,bool)
        marks[2] = self.seed
        with self.assertRaises(ValueError): lc.interpolate(self.ct,self.lab,marks)
        marks[3,2,4] = True
        with self.assertRaises(ValueError): lc.interpolate(self.ct,self.lab,marks)

    def test_edges(self):
        self.lab[:] = 1
        for r,c in [(0,0),(-1,-1),(0,-1),(-1,0)]:
            seed = np.zeros_like(self.seed)
            seed[r,c]=True
            m = lc.suggest(self.ct,self.lab,seed,**self.spec)
            self.assertTrue(m[4,r,c])
            self.assertTrue(np.array_equal(m[4],seed))

    def test_randomized_invariants(self):
        rng = np.random.default_rng(173)
        for i in range(72):
            shape = tuple(rng.integers(6,21,size=3))
            a = rng.integers(0,256,shape,dtype=np.uint8)
            b = rng.choice(np.array([0,1,2],np.uint8),size=shape,p=[.4,.55,.05])
            d=i%3
            k=shape[d]//2
            s=np.moveaxis(b,d,0)[k]==1
            seed=s & (rng.random(s.shape)<.12)
            seed[tuple(np.argwhere(s)[0])]=True
            m=lc.suggest(a,b,seed,start=0,stop=shape[d]-1,index=k,axis="zyx"[d])
            np.testing.assert_array_equal(np.moveaxis(m,d,0)[k],seed)
            self.assertTrue((b[m]==1).all())
            lab,n=ndi.label(m, np.ones((3,)*3))
            self.assertEqual(n,len(np.unique(np.moveaxis(lab,d,0)[k][seed])))


class Workflow(unittest.TestCase):
    def setUp(self):
        root=tempfile.TemporaryDirectory()
        self.addCleanup(root.cleanup)
        self.root=Path(root.name)
        self.demo=self.root/"trial"
        self.n=lc.demo(self.demo)
        self.source=lc.read_stack(self.demo/"input.tif")
        self.manifest=lc._read_json(self.demo/"review/proposal.json")
        self.user={"proposal":lc._digest_json(self.manifest),
                   "zyx":self.manifest["zyx"][::3]}

    def test_round_trip(self):
        out=self.root/"accepted"
        count=lc.apply(self.source,self.manifest,self.user,out)
        changed=lc.read_stack(out/"labels.tif")
        self.assertEqual(np.count_nonzero(changed!=self.source),count)
        self.assertTrue((self.source[changed!=self.source]==1).all())
        self.assertTrue((changed[changed!=self.source]==0).all())
        restored=self.root/"reverted.tif"
        lc.undo(changed,lc._read_json(out/"audit.json"),restored)
        np.testing.assert_array_equal(lc.read_stack(restored),self.source)

    def test_reject_tampering(self):
        for patch in [{"zyx":[]},{"zyx":[[-1,0,0]]},{"zyx":[[0,0,0]]},{"proposal":"x"},
                      {"zyx":[[True,0,0]]},{"zyx":self.user["zyx"]*2}]:
            with self.assertRaises(ValueError):
                lc.apply(self.source,self.manifest,self.user|patch,self.root/"bad")
        with self.assertRaises(ValueError):
            lc.apply(self.source[::-1].copy() * 0,self.manifest,self.user,self.root/"bad")
        out=self.root/"accepted"
        lc.apply(self.source,self.manifest,self.user,out)
        changed=lc.read_stack(out/"labels.tif")
        audit=lc._read_json(out/"audit.json")
        audit["zyx"]=audit["zyx"][1:]
        with self.assertRaises(ValueError): lc.undo(changed,audit,self.root/"bad.tif")

    def test_no_clobber(self):
        with self.assertRaises(FileExistsError):
            lc.write_stack(self.demo/"input.tif",self.source)
        with self.assertRaises(FileExistsError):
            lc.apply(self.source,self.manifest,self.user,self.demo)

    @unittest.skipUnless(shutil.which("node"), "Node.js required for the viewer logic test")
    def test_viewer_logic(self):
        m=lc.read_stack(self.demo/"review/proposed_mask.tif")!=0
        for d,axis in enumerate("zyx"):
            folder=self.root/axis
            marked=np.flatnonzero(np.moveaxis(m,d,0).any((1,2))).tolist()
            lc.make_review(lc.read_stack(self.demo/"ct.tif"),self.source,m,axis,
                           marked,marked[0],marked[-1],folder)
            result=subprocess.check_output(["node", str(Path(__file__).with_name("test_view.cjs")),
                                            str(folder/"review.html")],text=True)
            selection=json.loads(result)
            self.assertEqual(sorted(selection["zyx"]),self.manifest["zyx"])
            self.assertEqual(lc.apply(self.source,lc._read_json(folder/"proposal.json"),selection,
                                       self.root/(axis+"approved")),self.n)
