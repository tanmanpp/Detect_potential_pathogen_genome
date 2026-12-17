import importlib.util
import json
import urllib.request
import urllib.error
import sys
import tempfile
import threading
import time
import unittest
from pathlib import Path
from unittest.mock import patch

SPEC = importlib.util.spec_from_file_location('pipeline_web_batch_test', Path(__file__).resolve().parents[1] / 'tools' / 'pipeline_web_app.py')
web = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = web
SPEC.loader.exec_module(web)

class BatchTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.reads = self.root / 'reads.fastq'
        self.reads.write_text('@read\nACGT\n+\nIIII\n')
        self.fields = {'detect_outdir': str(self.root / 'output'), 'detect_runtime': 'native'}
        self.jobs_patch = patch.object(web, 'JOBS_DIR', self.root / 'jobs')
        self.jobs_patch.start()
        web.JOBS.clear()
        web.BATCHES.clear()

    def tearDown(self):
        self.jobs_patch.stop()
        self.temp.cleanup()

    def rows(self, *names):
        return [{'sample_id': name, 'reads_path': str(self.reads)} for name in names]

    def wait(self, batch):
        deadline = time.monotonic() + 8
        while batch['status'] in {'queued', 'running'} and time.monotonic() < deadline:
            time.sleep(.02)
        self.assertNotIn(batch['status'], {'queued', 'running'})
        batch['thread'].join(timeout=5)

    def test_validation_is_atomic_and_normalizes_duplicates(self):
        rows = self.rows('sample A', 'sample_A', '')
        rows.append({'sample_id': 'missing', 'reads_path': str(self.root / 'missing.fq')})
        with self.assertRaises(web.BatchValidationError) as error:
            web.prepare_detect_batch(self.fields, rows)
        self.assertEqual([e['row'] for e in error.exception.errors], [2, 3, 4])
        self.assertFalse((self.root / 'output').exists())
        self.assertEqual(web.JOBS, {})
        for path in ['', ' ', '""']:
            with self.assertRaises(ValueError):
                web.prepare_detect_batch(dict(self.fields, detect_outdir=path), self.rows('valid'))

    def test_dorado_promotes_only_its_fastqs_to_selected_directory(self):
        out = self.root / 'chosen output'
        out.mkdir()
        unrelated = out / 'previous.fastq'
        unrelated.write_bytes(b'previous')
        pod5 = self.root / 'reads.pod5'
        pod5.touch()
        job = web.make_job('dorado', 'example', 'native', out, pod5,
                           {'dorado_model': 'hac', 'dorado_kit_name': 'test'})
        def demux(_job, _log, work, *_settings):
            staged = work / 'demux'
            staged.mkdir()
            (staged / 'barcode01.fastq').write_bytes(b'new reads')
            return staged
        with patch.object(web, 'run_dorado', side_effect=demux):
            with (self.root / 'test.log').open('w') as log:
                self.assertEqual(web.preprocess_reads_for_job(job, log), out)
        self.assertEqual(sorted(p.name for p in out.iterdir()), ['barcode01.fastq', 'previous.fastq'])
        self.assertEqual([row['name'] for row in web.list_result_files(job)], ['barcode01.fastq'])
        self.assertEqual(unrelated.read_bytes(), b'previous')

    def test_dorado_collision_keeps_existing_file_and_rolls_back(self):
        out = self.root / 'dest'
        stage = self.root / 'stage'
        out.mkdir()
        stage.mkdir()
        (out / 'b.fastq').write_bytes(b'existing')
        sources = [stage / 'a.fastq', stage / 'b.fastq']
        for path in sources:
            path.write_bytes(b'new')
        with self.assertRaisesRegex(FileExistsError, 'Choose another output folder'):
            web.publish_demux_files(sources, out)
        self.assertFalse((out / 'a.fastq').exists())
        self.assertEqual((out / 'b.fastq').read_bytes(), b'existing')

    def test_batch_keeps_shared_rrna_settings(self):
        bundle = str(self.root / 'marker bundle')
        settings = dict(self.fields, rrna_reference=bundle, rrna_taxonomy=str(self.root / 'taxonomy'),
                        skip_kraken='1')
        for job in web.prepare_detect_batch(settings, self.rows('a', 'b')):
            args = web.build_pipeline_args(job.fields, job.reads_path, job.outdir, job.runtime)
            self.assertEqual(args[args.index('--rrna_reference') + 1], bundle)
            self.assertEqual(args[args.index('--rrna_taxonomy') + 1], settings['rrna_taxonomy'])
            self.assertIn('--skip_kraken', args)

    def test_sequential_execution_continues_after_failure(self):
        jobs = web.prepare_detect_batch(self.fields, self.rows('a', 'b', 'c'))
        order = self.root / 'order.txt'
        def command(args, runtime):
            sid = args[args.index('-sid') + 1]
            code = f"from pathlib import Path; import time; p=Path({str(order)!r}); f=p.open('a'); f.write({('start '+sid+chr(10))!r}); f.close(); time.sleep(.05); f=p.open('a'); f.write({('end '+sid+chr(10))!r}); f.close(); raise SystemExit({1 if sid == 'b' else 0})"
            return [sys.executable, '-c', code]
        with patch.object(web, 'build_command', command):
            batch = web.start_batch(jobs)
            self.wait(batch)
        self.assertEqual(order.read_text().splitlines(), ['start a', 'end a', 'start b', 'end b', 'start c', 'end c'])
        self.assertEqual([j.status for j in jobs], ['finished', 'failed', 'finished'])
        self.assertEqual(web.batch_payload(batch)['completed'], 3)
        self.assertEqual(jobs[0].final_dir, self.root / 'output' / 'a' / 'final_results')

    def test_cancel_queued_sample_and_preserve_cancel_status(self):
        jobs = web.prepare_detect_batch(self.fields, self.rows('a', 'b'))
        web.write_job_state(jobs[0])
        web.cancel_job(jobs[0])
        with patch.object(web, 'build_command', return_value=[sys.executable, '-c', 'pass']):
            batch = web.start_batch(jobs)
            self.wait(batch)
        self.assertEqual([j.status for j in jobs], ['cancelled', 'finished'])

    def test_http_batch_api_and_row_errors(self):
        server = web.ThreadingHTTPServer(('127.0.0.1', 0), web.Handler)
        thread = threading.Thread(target=server.serve_forever, daemon=True)
        thread.start()
        url = f'http://127.0.0.1:{server.server_port}'
        def post(path, data):
            request = urllib.request.Request(url + path, data=json.dumps(data).encode(), headers={'Content-Type': 'application/json'})
            return urllib.request.urlopen(request, timeout=5)
        try:
            with self.assertRaises(urllib.error.HTTPError) as error:
                post('/api/batches/detect', {'fields': self.fields, 'samples': self.rows('a', 'A')})
            self.assertEqual(error.exception.code, 400)
            self.assertEqual(json.load(error.exception)['errors'][0]['row'], 2)
            error.exception.close()
            self.assertEqual(web.JOBS, {})
            with patch.object(web, 'build_command', return_value=[sys.executable, '-c', 'pass']):
                with post('/api/batches/detect', {'fields': self.fields, 'samples': self.rows('a', 'b')}) as response:
                    self.assertEqual(response.status, 201)
                    data = json.load(response)
                self.wait(web.BATCHES[data['id']])
            with urllib.request.urlopen(url + '/api/batches/' + data['id']) as response:
                data = json.load(response)
            self.assertEqual(data['completed'], 2)
            self.assertEqual([j['sample_id'] for j in data['jobs']], ['a', 'b'])
            with urllib.request.urlopen(url + '/api/jobs/' + data['jobs'][0]['id']) as response:
                self.assertEqual(Path(json.load(response)['final_dir']), self.root / 'output' / 'a' / 'final_results')
            with post('/api/batches/' + data['id'] + '/cancel', {}) as response:
                self.assertEqual(json.load(response)['status'], 'finished')
        finally:
            server.shutdown()
            server.server_close()
            thread.join(timeout=5)

    def test_cancel_running_sample_prevents_next_sample(self):
        jobs = web.prepare_detect_batch(self.fields, self.rows('a', 'b'))
        with patch.object(web, 'build_command', return_value=[sys.executable, '-c', 'import time; time.sleep(30)']):
            batch = web.start_batch(jobs)
            deadline = time.monotonic() + 5
            while jobs[0].process is None and time.monotonic() < deadline:
                time.sleep(.02)
            self.assertIsNotNone(jobs[0].process)
            with web.BATCH_LOCK:
                batch['stopped'] = True
                for job in jobs:
                    web.cancel_job(job)
            jobs[0].process.wait(timeout=5)
            self.wait(batch)
        self.assertEqual([j.status for j in jobs], ['cancelled', 'cancelled'])
        self.assertIsNone(jobs[1].process)

if __name__ == '__main__':
    unittest.main()
