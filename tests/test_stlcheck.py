import pathlib, tempfile, struct, unittest, sys
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
from stlcheck import inspect_mesh, read_stl
A=(0.,0.,0.); B=(1.,0.,0.); C=(0.,1.,0.); D=(0.,0.,1.)
T=[(A,C,B),(A,B,D),(A,D,C),(B,C,D)]
class MeshTest(unittest.TestCase):
    def test_tetrahedron(self):
        r=inspect_mesh(T); self.assertTrue(r["basic_integrity_pass"]);self.assertAlmostEqual(r["signed_volume"],1/6)
    def test_open(self):
        r=inspect_mesh(T[:-1]);self.assertFalse(r["basic_integrity_pass"]);self.assertEqual(r["boundary_edges"],3)
    def test_winding(self):
        r=inspect_mesh(T[:-1]+[T[-1][::-1]]);self.assertEqual(r["inconsistent_winding_edges"],3)
    def test_duplicate(self):
        r=inspect_mesh(T+[T[0]]);self.assertEqual(r["duplicate_triangles"],1);self.assertEqual(r["nonmanifold_edges"],3)
    def test_degenerate(self):
        self.assertEqual(inspect_mesh(T+[(A,A,B)])["degenerate_triangles"],1)
    def test_nonfinite(self):
        self.assertEqual(inspect_mesh(T+[(A,B,(float("nan"),0,0))])["nonfinite_triangles"],1)
    def test_binary(self):
        raw=b"solid misleading header".ljust(80,b"\0")+struct.pack("<I",len(T))
        for tri in T:raw+=struct.pack("<12fH",0,0,0,*[x for v in tri for x in v],0)
        with tempfile.TemporaryDirectory() as d:
            p=pathlib.Path(d)/"a.stl";p.write_bytes(raw);mesh,fmt=read_stl(p)
            self.assertEqual(fmt,"binary");self.assertEqual(mesh,T)
    def test_ascii(self):
        txt="solid test\n"
        for tri in T:
            txt+="facet normal 0 0 0\n outer loop\n"+"".join("vertex %s %s %s\n"%v for v in tri)+"endloop\nendfacet\n"
        txt+="endsolid test\n"
        with tempfile.TemporaryDirectory() as d:
            p=pathlib.Path(d)/"a.stl";p.write_text(txt);mesh,fmt=read_stl(p)
            self.assertEqual(fmt,"ascii");self.assertEqual(mesh,T)
            p.write_text(txt.replace("endfacet","bad",1))
            with self.assertRaises(ValueError):read_stl(p)
if __name__=="__main__":unittest.main()
