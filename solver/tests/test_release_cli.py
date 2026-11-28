"""Portable v1 runner checks: real solve, input refusal and timeout safety."""
import contextlib,io,json,subprocess,sys,tempfile,unittest
from pathlib import Path
from unittest.mock import patch
import run_graph
ROOT=Path(__file__).resolve().parents[1]

class ReleaseCLITests(unittest.TestCase):
    def test_complete_star_solve_saves_coefficients_and_samples(self):
        with tempfile.TemporaryDirectory() as directory:
            out=Path(directory)/'run'
            p=subprocess.run([sys.executable,str(ROOT/'run_graph.py'),'--input',str(ROOT/'examples/star.json'),'--out',str(out)],capture_output=True,text=True,timeout=120)
            self.assertEqual(p.returncode,0,p.stderr)
            r=json.loads((out/'result.json').read_text())
            self.assertTrue(r['accepted']);self.assertEqual(r['status'],'spatial_and_wave_resolved')
            self.assertEqual(len(r['spectrum']['frequencies']),10)
            self.assertEqual(len(r['displacement_coefficients']),10)
            self.assertTrue((out/'samples.npz').exists())

    def test_unknown_backend_is_rejected(self):
        d=json.loads((ROOT/'examples/star.json').read_text());d['method']='unknown'
        with self.assertRaisesRegex(ValueError,'Unknown method'):run_graph.configuration(d)

    def test_sample_export_failure_revokes_acceptance(self):
        import numpy as np
        with tempfile.TemporaryDirectory() as directory:
            out=Path(directory)
            with patch.object(np,'savez_compressed',side_effect=OSError('deliberate export failure')):
                code=run_graph.worker(ROOT/'examples/star.json',out)
            r=json.loads((out/'_worker_result.json').read_text())
            self.assertEqual(code,1);self.assertFalse(r['accepted'])
            self.assertEqual(r['stage'],'samples');self.assertEqual(r['status'],'unexpected_error')

    def test_missing_edge_data_is_rejected(self):
        d=json.loads((ROOT/'examples/star.json').read_text());del d['wave']['displacement']['e0']
        with self.assertRaisesRegex(ValueError,'every edge'):run_graph.configuration(d)

    def test_timeout_never_accepts_partial_success(self):
        with tempfile.TemporaryDirectory() as directory:
            out=Path(directory)/'run'
            def interrupted(*args,**kwargs):
                (out/'_worker_result.json').write_text(json.dumps(dict(accepted=True,status='partial_success')))
                raise subprocess.TimeoutExpired('worker',.01)
            with patch.object(run_graph.subprocess,'run',side_effect=interrupted),contextlib.redirect_stdout(io.StringIO()):
                code=run_graph.main(['--input',str(ROOT/'examples/star.json'),'--out',str(out),'--timeout','.01'])
            r=json.loads((out/'result.json').read_text())
            self.assertEqual(code,1);self.assertFalse(r['accepted']);self.assertEqual(r['status'],'deadline_exhausted')

    def test_existing_output_directory_is_not_overwritten(self):
        with tempfile.TemporaryDirectory() as directory:
            p=Path(directory)/'keep.txt';p.write_text('original')
            with self.assertRaises(FileExistsError):
                run_graph.main(['--input',str(ROOT/'examples/star.json'),'--out',directory])
            self.assertEqual(p.read_text(),'original')

    def test_unknown_settings_are_not_silently_ignored(self):
        d=json.loads((ROOT/'examples/star.json').read_text());d['settings']={'invented_tolerance':1}
        with self.assertRaisesRegex(ValueError,'unknown keys'):run_graph.configuration(d)

if __name__=='__main__':unittest.main()
