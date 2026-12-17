#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Local web API for Detect_potential_pathogen_pipeline.py.

The browser submits a FASTQ file and pipeline options to this server. The server
then runs the existing command-line pipeline either natively or through WSL.
"""

from __future__ import annotations

import json
import mimetypes
import os
import re
import shlex
import shutil
import signal
import subprocess
import sys
import tempfile
import threading
import time
import uuid
from dataclasses import dataclass, field
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path, PureWindowsPath
from urllib.parse import quote, unquote, urlparse

try:
    import tkinter as tk
    from tkinter import filedialog
except Exception:
    tk = None
    filedialog = None


PROJECT_ROOT = Path(__file__).resolve().parents[1]
TOOLS_DIR = PROJECT_ROOT / "tools"
WEB_DIR = PROJECT_ROOT / "web"
RUNS_DIR = PROJECT_ROOT / "web_runs"
JOBS_DIR = RUNS_DIR / "jobs"
RESULTS_DIR = RUNS_DIR / "results"
DEFAULT_HUMAN_REFERENCE = PROJECT_ROOT / "ref" / "GCF_000001405.40_GRCh38.p14_genomic.fna.gz"
DEFAULT_RCF_ENV = os.environ.get("PATHOGEN_RCF_ENV", "DPPP-rcf")

PIPELINE_SCRIPT = TOOLS_DIR / "Detect_potential_pathogen_pipeline.py"
SUMMARY_SCRIPT = TOOLS_DIR / "generate_pipeline_summary_html.py"
KRAKEN_HTML_SCRIPT = TOOLS_DIR / "kraken2_html_excel_report.py"
MAPPING_SCRIPT = TOOLS_DIR / "mapping_multi_genomes.py"
BLAST_SCRIPT = TOOLS_DIR / "run_blastn_with_virulent_database.sh"

DEFAULT_RUNTIME = os.environ.get("PATHOGEN_WEB_RUNTIME", "auto").lower()
DEFAULT_WSL_DISTRO = os.environ.get("PATHOGEN_WEB_WSL_DISTRO", "")


@dataclass
class Job:
    id: str
    job_type: str
    sample_id: str
    created_at: float
    job_dir: Path
    outdir: Path
    reads_path: Path
    fields: dict[str, str]
    runtime: str
    command: list[str] = field(default_factory=list)
    process: subprocess.Popen | None = None
    status: str = "queued"
    returncode: int | None = None
    error: str | None = None
    lock: threading.Lock = field(default_factory=threading.Lock)
    demux_files: tuple[str, ...] = ()

    @property
    def log_path(self) -> Path:
        return self.job_dir / "web_runner.log"

    @property
    def sample_dir(self) -> Path:
        return self.outdir / self.sample_id

    @property
    def final_dir(self) -> Path:
        return self.sample_dir / "final_results"

    @property
    def preprocess_dir(self) -> Path:
        return self.job_dir

    @property
    def pipeline_log_path(self) -> Path:
        return self.sample_dir / "logs" / f"{self.sample_id}.pipeline.log"

    @property
    def demux_dir(self) -> Path:
        return self.outdir


JOBS: dict[str, Job] = {}
JOBS_LOCK = threading.Lock()
BATCHES: dict[str, dict] = {}
BATCH_LOCK = threading.RLock()


def sanitize_id(value: str) -> str:
    value = value.strip()
    value = re.sub(r"[^A-Za-z0-9_.-]+", "_", value)
    return value.strip("._-") or "sample"


def choose_runtime(requested: str) -> str:
    requested = (requested or DEFAULT_RUNTIME).lower()
    if requested == "auto":
        return "wsl" if os.name == "nt" and shutil.which("wsl") else "native"
    if requested in {"wsl", "native"}:
        return requested
    raise ValueError("runtime must be auto, wsl, or native")


def windows_path_to_wsl(path: Path | str) -> str:
    raw = str(path)
    if raw.startswith("/"):
        return raw
    win = PureWindowsPath(raw)
    drive = win.drive.rstrip(":").lower()
    if not drive:
        return raw.replace("\\", "/")
    rest = "/".join(win.parts[1:])
    return f"/mnt/{drive}/{rest}"


def wsl_path_to_windows(path: Path | str) -> str:
    raw = str(path).strip()
    match = re.match(r"^/mnt/([A-Za-z])/(.*)$", raw)
    if not match:
        return raw
    drive = match.group(1).upper()
    rest = match.group(2).replace("/", "\\")
    return f"{drive}:\\{rest}" if rest else f"{drive}:\\"


def looks_like_windows_path(value: str) -> bool:
    return bool(re.match(r"^[A-Za-z]:[\\/]", value.strip()))


def clean_user_path(value: str) -> str:
    value = value.strip()
    while len(value) >= 2 and value[0] == value[-1] and value[0] in {"'", '"'}:
        value = value[1:-1].strip()
    return value


def normalize_dorado_model(value: str) -> str:
    model = clean_user_path(value).lower()
    allowed = {"fast", "hac", "sup"}
    if model not in allowed:
        raise ValueError("dorado_model must be one of: fast, hac, sup")
    return model


def normalize_dorado_device(value: str) -> str:
    device = clean_user_path(value).lower()
    allowed = {"auto", "cpu", "cuda:all"}
    if device not in allowed:
        raise ValueError("dorado_device must be one of: auto, cpu, cuda:all")
    return device


def is_detect_reads_input(path: Path) -> bool:
    if not path.is_file():
        return False
    name = path.name.lower()
    return any(
        name.endswith(suffix)
        for suffix in (".fastq", ".fq", ".fastq.gz", ".fq.gz", ".fa", ".fasta", ".fa.gz", ".fasta.gz")
    )


def is_pod5_input(path: Path) -> bool:
    if path.is_file():
        return path.suffix.lower() == ".pod5"
    if path.is_dir():
        return any(p.suffix.lower() == ".pod5" for p in path.glob("*.pod5"))
    return False


def strip_all_suffixes(name: str) -> str:
    p = Path(name)
    while p.suffix:
        p = Path(p.stem)
    return p.name


def runtime_path(value: Path | str, runtime: str) -> str:
    text = str(value)
    if runtime == "wsl":
        if looks_like_windows_path(text) or (os.name == "nt" and not text.startswith("/")):
            return windows_path_to_wsl(text)
    return text


def user_path(value: str, runtime: str) -> str:
    value = clean_user_path(value)
    if not value:
        return value
    if looks_like_windows_path(value):
        if runtime == "wsl" or os.name != "nt":
            return windows_path_to_wsl(value)
        return value
    if value.startswith("/mnt/") and runtime == "native" and os.name == "nt":
        return wsl_path_to_windows(value)
    return value


def resolve_output_dir(value: str, runtime: str) -> Path:
    value = clean_user_path(value)
    if not value:
        raise ValueError("Please select an output root folder before starting the job")

    # On WSL/Linux hosts, accept Windows-style absolute paths from the UI.
    if os.name != "nt" and looks_like_windows_path(value):
        return Path(windows_path_to_wsl(value)).expanduser().resolve()

    if runtime == "wsl":
        # If the UI sends a Windows path while the pipeline runs in WSL,
        # keep it as a local Windows path on Windows hosts, but convert it to
        # a WSL mount path on POSIX hosts.
        if looks_like_windows_path(value):
            if os.name == "nt":
                return Path(value).expanduser().resolve()
            return Path(windows_path_to_wsl(value)).expanduser().resolve()

        # If the server itself runs on Windows and the UI sends a WSL mount
        # path, convert it back so the local server can create directories.
        if os.name == "nt" and value.startswith("/mnt/"):
            return Path(wsl_path_to_windows(value)).expanduser().resolve()

    return Path(value).expanduser().resolve()


def resolve_local_input_path(value: str) -> Path:
    value = clean_user_path(value)
    if not value:
        raise ValueError("reads_path is empty")
    if looks_like_windows_path(value):
        if os.name != "nt":
            return Path(windows_path_to_wsl(value)).expanduser().resolve()
        return Path(value).expanduser().resolve()
    if value.startswith("/mnt/") and os.name == "nt":
        return Path(wsl_path_to_windows(value)).expanduser().resolve()
    return Path(value).expanduser().resolve()


def picker_backend() -> str:
    """Prefer Windows Explorer dialogs when the server is running in WSL."""
    if os.name == "nt" or shutil.which("powershell.exe"):
        return "windows"
    if tk is not None and filedialog is not None:
        return "tk"
    return ""


def pick_windows_path(kind: str) -> str:
    dialogs = {
        "pod5_file": """
$utf8 = New-Object System.Text.UTF8Encoding($false)
[Console]::OutputEncoding = $utf8
$OutputEncoding = $utf8
Add-Type -AssemblyName System.Windows.Forms
$dialog = New-Object System.Windows.Forms.OpenFileDialog
$dialog.Title = 'Select POD5 file'
$dialog.Filter = 'POD5 files (*.pod5)|*.pod5|All files (*.*)|*.*'
if ($dialog.ShowDialog() -eq [System.Windows.Forms.DialogResult]::OK) { [Console]::Out.Write($dialog.FileName) }
""",
        "detect_reads_file": """
$utf8 = New-Object System.Text.UTF8Encoding($false)
[Console]::OutputEncoding = $utf8
$OutputEncoding = $utf8
Add-Type -AssemblyName System.Windows.Forms
$dialog = New-Object System.Windows.Forms.OpenFileDialog
$dialog.Title = 'Select detect pipeline reads'
$dialog.Filter = 'Reads files (*.fastq;*.fq;*.fastq.gz;*.fq.gz;*.fa;*.fasta;*.fa.gz;*.fasta.gz)|*.fastq;*.fq;*.fastq.gz;*.fq.gz;*.fa;*.fasta;*.fa.gz;*.fasta.gz|All files (*.*)|*.*'
if ($dialog.ShowDialog() -eq [System.Windows.Forms.DialogResult]::OK) { [Console]::Out.Write($dialog.FileName) }
""",
        "pod5_dir": """
$utf8 = New-Object System.Text.UTF8Encoding($false)
[Console]::OutputEncoding = $utf8
$OutputEncoding = $utf8
Add-Type -AssemblyName System.Windows.Forms
$dialog = New-Object System.Windows.Forms.FolderBrowserDialog
$dialog.Description = 'Select POD5 folder'
if ($dialog.ShowDialog() -eq [System.Windows.Forms.DialogResult]::OK) { [Console]::Out.Write($dialog.SelectedPath) }
""",
        "output_dir": """
$utf8 = New-Object System.Text.UTF8Encoding($false)
[Console]::OutputEncoding = $utf8
$OutputEncoding = $utf8
Add-Type -AssemblyName System.Windows.Forms
$dialog = New-Object System.Windows.Forms.FolderBrowserDialog
$dialog.Description = 'Select output folder'
$dialog.ShowNewFolderButton = $true
if ($dialog.ShowDialog() -eq [System.Windows.Forms.DialogResult]::OK) { [Console]::Out.Write($dialog.SelectedPath) }
""",
    }
    script = dialogs.get(kind)
    if not script:
        raise ValueError(f"Unsupported picker kind: {kind}")

    try:
        result = subprocess.run(
            ["powershell.exe", "-NoProfile", "-STA", "-Command", script],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            timeout=300,
            check=False,
        )
    except FileNotFoundError as exc:
        raise RuntimeError("Windows PowerShell is not available for the file picker") from exc
    except subprocess.TimeoutExpired as exc:
        raise RuntimeError("The file picker timed out without a selection") from exc

    if result.returncode != 0:
        detail = result.stderr.strip() or "Windows file picker failed"
        raise RuntimeError(detail)

    selected = result.stdout.strip()
    if not selected:
        raise ValueError("No path selected")
    return selected


def pick_local_path(kind: str) -> str:
    if picker_backend() == "windows":
        return pick_windows_path(kind)

    if tk is None or filedialog is None:
        raise RuntimeError("Native file picker is not available in this Python environment")

    root = tk.Tk()
    root.withdraw()
    root.attributes("-topmost", True)
    try:
        if kind == "pod5_file":
            selected = filedialog.askopenfilename(
                title="Select POD5 file",
                filetypes=[("POD5 files", "*.pod5"), ("All files", "*.*")],
            )
        elif kind == "detect_reads_file":
            selected = filedialog.askopenfilename(
                title="Select detect pipeline reads",
                filetypes=[
                    ("Reads files", "*.fastq *.fq *.fastq.gz *.fq.gz *.fa *.fasta *.fa.gz *.fasta.gz"),
                    ("All files", "*.*"),
                ],
            )
        elif kind == "pod5_dir":
            selected = filedialog.askdirectory(title="Select POD5 folder")
        elif kind == "output_dir":
            selected = filedialog.askdirectory(title="Select output folder")
        else:
            raise ValueError(f"Unsupported picker kind: {kind}")
    finally:
        root.destroy()

    if not selected:
        raise ValueError("No path selected")
    return str(Path(selected).resolve())


def parse_bool(value: str | None) -> bool:
    return str(value or "").lower() in {"1", "true", "yes", "on"}


def get_field(fields: dict[str, str], name: str, default: str = "") -> str:
    value = fields.get(name, default)
    return value.strip() if isinstance(value, str) else default


def build_pipeline_args(fields: dict[str, str], reads_path: Path, outdir: Path, runtime: str) -> list[str]:
    sample_id = sanitize_id(get_field(fields, "sample_id"))
    human_index = clean_user_path(get_field(fields, "human_index")) or str(DEFAULT_HUMAN_REFERENCE)

    threads = get_field(fields, "threads", "8")
    min_len = get_field(fields, "min_len", "200")
    kraken_sc = get_field(fields, "kraken_sc", "0.2")
    blast_identity = get_field(fields, "blast_identity", "95")
    blast_scovs_min = get_field(fields, "blast_scovs_min", "0")
    args = [
        runtime_path(PIPELINE_SCRIPT, runtime),
        "-i", runtime_path(reads_path, runtime),
        "-sid", sample_id,
        "-o", runtime_path(outdir, runtime),
        "-t", threads,
        "--min_len", min_len,
        "--human_index", user_path(human_index, runtime),
        "--kraken_db", user_path(get_field(fields, "kraken_db", "/home/yilun/YiLun/kraken_database/standard"), runtime),
        "--rcf_env", get_field(fields, "rcf_env", DEFAULT_RCF_ENV),
        "--rcf_taxdb", user_path(get_field(fields, "rcf_taxdb", "/home/yilun/YiLun/kraken_database/standard"), runtime),
        "--kraken_sc", kraken_sc,
        "--kraken_html_script", runtime_path(KRAKEN_HTML_SCRIPT, runtime),
        "--mapping_script", runtime_path(MAPPING_SCRIPT, runtime),
        "--vg_bacteria", runtime_path(PROJECT_ROOT / "Bacteria", runtime),
        "--vg_virus", runtime_path(PROJECT_ROOT / "Virus", runtime),
        "--vg_parasite", runtime_path(PROJECT_ROOT / "Parasite", runtime),
        "--blast_script", runtime_path(BLAST_SCRIPT, runtime),
        "--vfdb", runtime_path(PROJECT_ROOT / "VFDB" / "VFDB_setA_nt_rename.fas", runtime),
        "--blast_identity", blast_identity,
        "--blast_scovs_min", blast_scovs_min,
    ]
    for setting in ("rrna_reference", "rrna_taxonomy"):
        if value := get_field(fields, setting):
            args.extend((f"--{setting}", user_path(value, runtime)))

    for flag in [
        "skip_len_filter",
        "skip_rm_human",
        "skip_flye",
        "skip_kraken",
        "skip_rrna",
        "skip_mapping",
        "skip_blast",
    ]:
        if parse_bool(fields.get(flag)):
            args.append(f"--{flag}")

    return args


def make_job(job_type: str, sample_id: str, runtime: str, outdir: Path, reads_path: Path, fields: dict[str, str]) -> Job:
    sample_id = sanitize_id(sample_id)
    job_id = f"{time.strftime('%Y%m%d-%H%M%S')}-{sample_id}-{uuid.uuid4().hex[:8]}"
    job_dir = JOBS_DIR / job_id
    return Job(
        id=job_id,
        job_type=job_type,
        sample_id=sample_id,
        created_at=time.time(),
        job_dir=job_dir,
        outdir=outdir,
        reads_path=reads_path,
        fields=fields,
        runtime=runtime,
    )


def build_command(pipeline_args: list[str], runtime: str) -> list[str]:
    if runtime == "wsl":
        shell_cmd = shlex.join(["python3", *pipeline_args])
        cmd = ["wsl"]
        if DEFAULT_WSL_DISTRO:
            cmd.extend(["-d", DEFAULT_WSL_DISTRO])
        cmd.extend(["bash", "-lc", shell_cmd])
        return cmd
    return [sys.executable, *pipeline_args]


def preprocess_reads_for_job(job: Job, log) -> Path:
    reads_path = job.reads_path
    if not is_pod5_input(reads_path):
        return reads_path

    dorado_model = normalize_dorado_model(get_field(job.fields, "dorado_model"))
    dorado_device = normalize_dorado_device(get_field(job.fields, "dorado_device", "auto"))
    dorado_kit_name = get_field(job.fields, "dorado_kit_name")
    if not dorado_model:
        raise ValueError("dorado_model is required when input reads are POD5")
    if not dorado_kit_name:
        raise ValueError("dorado_kit_name is required when input reads are POD5")

    # Use a private staging directory on the same filesystem as the selected output.
    with tempfile.TemporaryDirectory(prefix=".dppp-dorado-", dir=job.demux_dir) as staging:
        work_dir = Path(staging)
        demux_dir = run_dorado(job, log, work_dir, dorado_model, dorado_device, dorado_kit_name)
        candidates = sorted({fp for pattern in ("*.fastq", "*.fq", "*.fastq.gz", "*.fq.gz")
                             for fp in demux_dir.rglob(pattern) if fp.is_file()})
        if not candidates:
            raise FileNotFoundError("Dorado demux completed but no FASTQ files were produced")
        with job.lock:
            if job.status == "cancelled":
                return job.demux_dir
            job.demux_files = publish_demux_files(candidates, job.demux_dir)
    log.write(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] STEP 0 DONE: "
              f"Dorado created {len(job.demux_files)} FASTQ files in {job.demux_dir}\n")
    log.flush()
    return job.demux_dir


def publish_demux_files(sources: list[Path], destination: Path) -> tuple[str, ...]:
    names = tuple(source.name for source in sources)
    if len({name.casefold() for name in names}) != len(names):
        raise ValueError("Dorado produced duplicate FASTQ filenames")
    reserved = []
    try:
        for name in names:
            target = destination / name
            # Reserve every filename before moving any output. Never overwrite another run.
            with target.open("xb"):
                reserved.append(target)
        for source, target in zip(sources, reserved):
            source.replace(target)
    except OSError as exc:
        for target in reserved:
            target.unlink(missing_ok=True)
        if isinstance(exc, FileExistsError):
            raise FileExistsError(f"Demux output already exists: {exc.filename}. Choose another output folder.") from exc
        raise
    return names


def run_dorado(job, log, work_dir, dorado_model, dorado_device, dorado_kit_name):
    reads_path = job.reads_path
    basecalled_fastq = work_dir / f"{job.sample_id}.basecalled.fastq"
    demux_dir = work_dir / "demux"
    demux_dir.mkdir(parents=True, exist_ok=True)

    log.write(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] STEP 0 START: Dorado basecaller + demux\n")
    log.flush()

    if job.runtime == "wsl":
        pod5_arg = runtime_path(reads_path, job.runtime)
        fastq_arg = runtime_path(basecalled_fastq, job.runtime)
        demux_arg = runtime_path(demux_dir, job.runtime)
        basecaller_cmd = ["wsl"]
        demux_cmd = ["wsl"]
        if DEFAULT_WSL_DISTRO:
            basecaller_cmd.extend(["-d", DEFAULT_WSL_DISTRO])
            demux_cmd.extend(["-d", DEFAULT_WSL_DISTRO])
        basecaller_cmd.extend(["bash", "-lc", shlex.join(["dorado", "basecaller", dorado_model, pod5_arg, "--device", dorado_device, "--no-trim", "--emit-fastq"]) + f" > {shlex.quote(fastq_arg)}"])
        demux_cmd.extend(["bash", "-lc", shlex.join(["dorado", "demux", "--kit-name", dorado_kit_name, "--emit-fastq", "--output-dir", demux_arg, fastq_arg])])
        log.write(f"CMD:\n{shlex.join(basecaller_cmd)}\n")
        log.flush()
        rc = subprocess.run(basecaller_cmd, cwd=str(PROJECT_ROOT), stdout=log, stderr=subprocess.STDOUT, text=True).returncode
        if rc != 0:
            raise RuntimeError(f"Dorado preprocessing failed (exit={rc}): {shlex.join(basecaller_cmd)}")
    else:
        if not shutil.which("dorado"):
            raise FileNotFoundError("dorado was not found in PATH")
        basecaller_cmd = ["dorado", "basecaller", dorado_model, str(reads_path), "--device", dorado_device, "--no-trim", "--emit-fastq"]
        demux_cmd = ["dorado", "demux", "--kit-name", dorado_kit_name, "--emit-fastq", "--output-dir", str(demux_dir), str(basecalled_fastq)]
        log.write(f"CMD:\n{shlex.join(basecaller_cmd)} > {str(basecalled_fastq)}\n")
        log.flush()
        with basecalled_fastq.open("wb") as fastq_fh:
            rc = subprocess.run(basecaller_cmd, cwd=str(PROJECT_ROOT), stdout=fastq_fh, stderr=log, text=False).returncode
        if rc != 0:
            raise RuntimeError(f"Dorado preprocessing failed (exit={rc}): {shlex.join(basecaller_cmd)}")

    log.write(f"CMD:\n{shlex.join(demux_cmd)}\n")
    log.flush()
    rc = subprocess.run(demux_cmd, cwd=str(PROJECT_ROOT), stdout=log, stderr=subprocess.STDOUT, text=True).returncode
    if rc != 0:
        raise RuntimeError(f"Dorado preprocessing failed (exit={rc}): {shlex.join(demux_cmd)}")

    return demux_dir


def validate_pod5_input(job: Job) -> None:
    if not job.reads_path.exists():
        raise ValueError(f"POD5 input not found: {job.reads_path}")
    if not is_pod5_input(job.reads_path):
        raise ValueError("This interface requires a POD5 file or a folder containing .pod5 files")


def validate_detect_reads_input(job: Job) -> None:
    if not job.reads_path.exists():
        raise ValueError(f"Detect pipeline reads not found: {job.reads_path}")
    if not is_detect_reads_input(job.reads_path):
        raise ValueError("Detect pipeline requires a FASTQ/FASTA reads file")


def write_job_state(job: Job) -> None:
    payload = {
        "id": job.id,
        "job_type": job.job_type,
        "sample_id": job.sample_id,
        "created_at": job.created_at,
        "status": job.status,
        "returncode": job.returncode,
        "runtime": job.runtime,
        "outdir": str(job.outdir),
        "command": job.command,
        "error": job.error,
    }
    job.job_dir.mkdir(parents=True, exist_ok=True)
    (job.job_dir / "job.json").write_text(json.dumps(payload, indent=2), encoding="utf-8")


def start_job(job: Job, *, background: bool = True) -> None:
    def runner() -> None:
        with job.lock:
            if job.status == "cancelled":
                return
            job.status = "running"
            write_job_state(job)

        with job.log_path.open("a", encoding="utf-8", errors="replace") as log:
            log.write(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] Starting job {job.id}\n")
            log.write(f"Job type: {job.job_type}\n")
            log.write(f"Runtime: {job.runtime}\n")
            log.flush()
            try:
                if job.job_type == "dorado":
                    validate_pod5_input(job)
                    demux_dir = preprocess_reads_for_job(job, log)
                    log.write(f"Dorado output folder: {demux_dir}\n")
                    log.flush()
                    rc = 0
                elif job.job_type == "detect":
                    validate_detect_reads_input(job)
                    pipeline_args = build_pipeline_args(job.fields, job.reads_path, job.outdir, job.runtime)
                    job.command = build_command(pipeline_args, job.runtime)
                    if job.runtime == "wsl":
                        pid_file = runtime_path(job.job_dir / "pipeline.pid", "wsl")
                        stop_file = runtime_path(job.job_dir / "cancel.requested", "wsl")
                        wrapper = (f"echo $$ > {shlex.quote(pid_file)}; "
                                   f"if [ -e {shlex.quote(stop_file)} ]; then exit 130; fi; "
                                   "exec " + shlex.join(["python3", *pipeline_args]))
                        job.command[-1] = "exec setsid bash -c " + shlex.quote(wrapper)
                    write_job_state(job)
                    log.write("Command:\n")
                    log.write(shlex.join(job.command) + "\n\n")
                    log.flush()
                    with job.lock:
                        if job.status == "cancelled":
                            return
                        job.process = subprocess.Popen(
                            job.command,
                            cwd=str(PROJECT_ROOT),
                            stdout=log,
                            stderr=subprocess.STDOUT,
                            text=True,
                            start_new_session=os.name != "nt",
                        )
                    rc = job.process.wait()
                else:
                    raise ValueError(f"Unsupported job type: {job.job_type}")
                with job.lock:
                    job.returncode = rc
                    if job.status != "cancelled":
                        job.status = "finished" if rc == 0 else "failed"
                        if rc != 0:
                            job.error = f"Pipeline exited with code {rc}; see the sample log for details"
            except Exception as exc:
                with job.lock:
                    job.error = str(exc)
                    if job.status != "cancelled":
                        job.status = "failed"
                log.write(f"\n[ERROR] {exc}\n")

        write_job_state(job)

    if background:
        threading.Thread(target=runner, daemon=True).start()
    else:
        runner()


def cancel_job(job: Job) -> None:
    with job.lock:
        if job.status in {"queued", "running"}:
            job.status = "cancelled"
            (job.job_dir / "cancel.requested").touch()
            if job.process is not None and job.process.poll() is None:
                if job.runtime == "wsl":
                    pid_file = runtime_path(job.job_dir / "pipeline.pid", "wsl")
                    command = ["wsl"]
                    if DEFAULT_WSL_DISTRO:
                        command.extend(["-d", DEFAULT_WSL_DISTRO])
                    command.extend(["bash", "-lc", f"if [ -f {shlex.quote(pid_file)} ]; then read -r pid < {shlex.quote(pid_file)}; case $pid in ''|*[!0-9]*) exit 1;; esac; kill -KILL -- -$pid 2>/dev/null || true; fi"])
                    subprocess.run(command, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=10)
                elif os.name == "nt":
                    result = subprocess.run(["taskkill", "/PID", str(job.process.pid), "/T", "/F"],
                                            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=10)
                    if result.returncode and job.process.poll() is None:
                        job.process.kill()
                else:
                    try:
                        os.killpg(job.process.pid, signal.SIGKILL)
                    except ProcessLookupError:
                        pass
            write_job_state(job)


def prepare_detect_batch(fields: dict, rows: list) -> list[Job]:
    if not isinstance(fields, dict) or not all(isinstance(v, str) for v in fields.values()):
        raise ValueError("Invalid shared settings")
    if not isinstance(rows, list) or not rows:
        raise ValueError("Add at least one sample")
    runtime = choose_runtime(get_field(fields, "detect_runtime", DEFAULT_RUNTIME))
    outdir = resolve_output_dir(get_field(fields, "detect_outdir"), runtime)
    jobs, errors, seen = [], [], set()
    for number, row in enumerate(rows, 1):
        try:
            if not isinstance(row, dict):
                raise ValueError("Invalid sample row")
            raw_id = get_field(row, "sample_id")
            if not raw_id:
                raise ValueError("Sample ID is required")
            sid = sanitize_id(raw_id)
            if sid.casefold() in seen:
                raise ValueError(f"Duplicate Sample ID after normalization: {sid}")
            seen.add(sid.casefold())
            reads = resolve_local_input_path(get_field(row, "reads_path"))
            if not is_detect_reads_input(reads):
                raise ValueError("Reads must be an existing FASTQ/FASTA file")
            job_fields = dict(fields, sample_id=sid, detect_reads_path=str(reads))
            jobs.append(make_job("detect", sid, runtime, outdir, reads, job_fields))
        except ValueError as exc:
            errors.append({"row": number, "error": str(exc)})
    if errors:
        raise BatchValidationError(errors)
    return jobs


class BatchValidationError(ValueError):
    def __init__(self, errors):
        super().__init__("Please correct the highlighted sample rows")
        self.errors = errors


def batch_payload(batch: dict) -> dict:
    with BATCH_LOCK:
        jobs = [{"id": j.id, "sample_id": j.sample_id, "reads_path": str(j.reads_path),
                 "status": j.status, "error": j.error, "returncode": j.returncode} for j in batch["jobs"]]
        terminal = {"finished", "failed", "cancelled"}
        return {"id": batch["id"], "status": batch["status"], "jobs": jobs,
                "completed": sum(j["status"] in terminal for j in jobs), "total": len(jobs),
                "outdir": str(batch["jobs"][0].outdir)}


def start_batch(jobs: list[Job]) -> dict:
    batch = {"id": uuid.uuid4().hex, "jobs": jobs, "status": "queued", "stopped": False}
    jobs[0].outdir.mkdir(parents=True, exist_ok=True)
    for job in jobs:
        write_job_state(job)
    with JOBS_LOCK:
        JOBS.update({j.id: j for j in jobs})
    with BATCH_LOCK:
        BATCHES[batch["id"]] = batch
    def runner():
        with BATCH_LOCK:
            if batch["stopped"]:
                return
            batch["status"] = "running"
        for job in jobs:
            with BATCH_LOCK:
                if batch["stopped"]:
                    break
            start_job(job, background=False)
        with BATCH_LOCK:
            batch["status"] = "cancelled" if batch["stopped"] else "finished"
    batch["thread"] = threading.Thread(target=runner, daemon=True)
    batch["thread"].start()
    return batch


def parse_multipart(body: bytes, content_type: str) -> tuple[dict[str, str], dict[str, tuple[str, bytes]]]:
    match = re.search(r"boundary=(?P<boundary>[^;]+)", content_type)
    if not match:
        raise ValueError("Missing multipart boundary")
    boundary = match.group("boundary").strip('"').encode()
    fields: dict[str, str] = {}
    files: dict[str, tuple[str, bytes]] = {}

    for part in body.split(b"--" + boundary):
        part = part.strip()
        if not part or part == b"--":
            continue
        if part.endswith(b"--"):
            part = part[:-2].strip()
        header_blob, _, data = part.partition(b"\r\n\r\n")
        if not header_blob:
            continue
        data = data.rstrip(b"\r\n")
        headers = header_blob.decode("utf-8", errors="replace").split("\r\n")
        disposition = next((h for h in headers if h.lower().startswith("content-disposition:")), "")
        name_match = re.search(r'name="([^"]+)"', disposition)
        if not name_match:
            continue
        name = name_match.group(1)
        filename_match = re.search(r'filename="([^"]*)"', disposition)
        if filename_match:
            filename = Path(filename_match.group(1)).name or "reads.fastq"
            files[name] = (filename, data)
        else:
            fields[name] = data.decode("utf-8", errors="replace")

    return fields, files


def tail_file(path: Path, max_bytes: int = 120_000) -> str:
    if not path.exists():
        return ""
    size = path.stat().st_size
    with path.open("rb") as fh:
        if size > max_bytes:
            fh.seek(size - max_bytes)
        data = fh.read()
    return data.decode("utf-8", errors="replace")


def list_result_files(job: Job) -> list[dict[str, str | int]]:
    base_dir = job.demux_dir if job.job_type == "dorado" else job.final_dir
    files = (base_dir / name for name in sorted(job.demux_files)) if job.job_type == "dorado" else sorted(base_dir.rglob("*"))

    out = []
    for fp in files:
        if fp.is_file():
            rel = fp.relative_to(base_dir).as_posix()
            out.append({
                "name": rel,
                "size": fp.stat().st_size,
                "url": f"/api/jobs/{quote(job.id)}/files/{quote(rel, safe='')}",
            })
    return out


def job_payload(job: Job) -> dict:
    if job.process is not None and job.status == "running":
        rc = job.process.poll()
        if rc is not None:
            job.returncode = rc
            job.status = "finished" if rc == 0 else "failed"
            write_job_state(job)

    summary_files = [f for f in list_result_files(job) if str(f["name"]).endswith(".summary_report.html")]
    return {
        "id": job.id,
        "job_type": job.job_type,
        "sample_id": job.sample_id,
        "status": job.status,
        "returncode": job.returncode,
        "runtime": job.runtime,
        "created_at": job.created_at,
        "outdir": str(job.outdir),
        "sample_dir": str(job.sample_dir),
        "final_dir": str(job.final_dir),
        "preprocess_dir": str(job.preprocess_dir),
        "demux_dir": str(job.demux_dir),
        "error": job.error,
        "logs": {
            "web_runner": tail_file(job.log_path),
            "pipeline": tail_file(job.pipeline_log_path) if job.job_type == "detect" else "",
        },
        "files": list_result_files(job),
        "summary_url": summary_files[0]["url"] if summary_files else None,
    }


class Handler(BaseHTTPRequestHandler):
    server_version = "PathogenPipelineWeb/0.1"

    def log_message(self, fmt: str, *args) -> None:
        sys.stderr.write("[%s] %s\n" % (time.strftime("%H:%M:%S"), fmt % args))

    def send_json(self, payload: dict, status: int = 200) -> None:
        data = json.dumps(payload, ensure_ascii=False).encode("utf-8")
        try:
            self.send_response(status)
            self.send_header("Content-Type", "application/json; charset=utf-8")
            self.send_header("Content-Length", str(len(data)))
            self.end_headers()
            self.wfile.write(data)
        except (BrokenPipeError, ConnectionResetError):
            return

    def send_file(self, path: Path, download_name: str | None = None) -> None:
        if not path.exists() or not path.is_file():
            self.send_error(HTTPStatus.NOT_FOUND)
            return
        ctype = mimetypes.guess_type(path.name)[0] or "application/octet-stream"
        data = path.read_bytes()
        try:
            self.send_response(200)
            self.send_header("Content-Type", ctype)
            self.send_header("Content-Length", str(len(data)))
            if download_name:
                self.send_header("Content-Disposition", f'inline; filename="{download_name}"')
            self.end_headers()
            self.wfile.write(data)
        except (BrokenPipeError, ConnectionResetError):
            return

    def do_GET(self) -> None:
        parsed = urlparse(self.path)
        path = parsed.path

        if path in {"/", "/index.html"}:
            self.send_file(WEB_DIR / "index.html")
            return

        match = re.fullmatch(r"/web-assets/(.+)", path)
        if match:
            filename = Path(unquote(match.group(1))).name
            target = (WEB_DIR / filename).resolve()
            if not str(target).startswith(str(WEB_DIR.resolve())):
                self.send_error(HTTPStatus.BAD_REQUEST)
                return
            self.send_file(target, filename)
            return

        if path == "/api/health":
            self.send_json({
                "ok": True,
                "project_root": str(PROJECT_ROOT),
                "default_human_index": str(DEFAULT_HUMAN_REFERENCE),
                "human_reference_ready": DEFAULT_HUMAN_REFERENCE.is_file(),
                "runtime_default": DEFAULT_RUNTIME,
                "wsl_available": bool(shutil.which("wsl")),
                "native_picker_available": bool(picker_backend()),
                "detect_picker_available": bool(picker_backend()),
                "picker_backend": picker_backend(),
            })
            return

        match = re.fullmatch(r"/api/batches/([^/]+)", path)
        if match:
            batch = BATCHES.get(unquote(match.group(1)))
            if not batch:
                self.send_error(HTTPStatus.NOT_FOUND)
                return
            self.send_json(batch_payload(batch))
            return

        if path == "/api/jobs":
            with JOBS_LOCK:
                jobs = [job_payload(job) for job in JOBS.values()]
            jobs.sort(key=lambda x: x["created_at"], reverse=True)
            self.send_json({"jobs": jobs})
            return

        match = re.fullmatch(r"/api/jobs/([^/]+)", path)
        if match:
            job = JOBS.get(unquote(match.group(1)))
            if not job:
                self.send_error(HTTPStatus.NOT_FOUND)
                return
            self.send_json(job_payload(job))
            return

        match = re.fullmatch(r"/api/jobs/([^/]+)/files/(.+)", path)
        if match:
            job = JOBS.get(unquote(match.group(1)))
            if not job:
                self.send_error(HTTPStatus.NOT_FOUND)
                return
            relpath = unquote(match.group(2))
            if job.job_type == "dorado" and relpath not in job.demux_files:
                self.send_error(HTTPStatus.NOT_FOUND)
                return
            base_dir = job.demux_dir if job.job_type == "dorado" else job.final_dir
            target = (base_dir / relpath).resolve()
            if not target.is_relative_to(base_dir.resolve()):
                self.send_error(HTTPStatus.BAD_REQUEST)
                return
            self.send_file(target, Path(relpath).name)
            return

        self.send_error(HTTPStatus.NOT_FOUND)

    def do_POST(self) -> None:
        parsed = urlparse(self.path)

        if parsed.path in {"/api/pick/pod5-file", "/api/pick/pod5-dir", "/api/pick/output-dir"}:
            try:
                kind_map = {
                    "/api/pick/pod5-file": "pod5_file",
                    "/api/pick/pod5-dir": "pod5_dir",
                    "/api/pick/output-dir": "output_dir",
                }
                selected = pick_local_path(kind_map[parsed.path])
                self.send_json({"path": selected})
            except Exception as exc:
                self.send_json({"error": str(exc)}, status=400)
            return

        if parsed.path == "/api/pick/detect-reads-file":
            try:
                selected = pick_local_path("detect_reads_file")
                self.send_json({"path": selected})
            except Exception as exc:
                self.send_json({"error": str(exc)}, status=400)
            return

        if parsed.path == "/api/batches/detect":
            try:
                data = json.loads(self.rfile.read(int(self.headers.get("Content-Length", "0"))))
                if not isinstance(data, dict):
                    raise ValueError("Invalid batch request")
                jobs = prepare_detect_batch(data.get("fields"), data.get("samples"))
                batch = start_batch(jobs)
                self.send_json(batch_payload(batch), status=201)
            except BatchValidationError as exc:
                self.send_json({"error": str(exc), "errors": exc.errors}, status=400)
            except (ValueError, TypeError, OSError) as exc:
                self.send_json({"error": str(exc)}, status=400)
            return

        match = re.fullmatch(r"/api/batches/([^/]+)/cancel", parsed.path)
        if match:
            batch = BATCHES.get(unquote(match.group(1)))
            if not batch:
                self.send_error(HTTPStatus.NOT_FOUND)
                return
            with BATCH_LOCK:
                if batch["status"] in {"queued", "running"}:
                    batch["stopped"] = True
                    batch["status"] = "cancelled"
                    for job in batch["jobs"]:
                        cancel_job(job)
            self.send_json(batch_payload(batch))
            return

        if parsed.path == "/api/jobs/dorado":
            try:
                length = int(self.headers.get("Content-Length", "0"))
                if length <= 0:
                    raise ValueError("Empty request")
                fields, _files = parse_multipart(self.rfile.read(length), self.headers.get("Content-Type", ""))

                runtime = choose_runtime(get_field(fields, "dorado_runtime", DEFAULT_RUNTIME))
                reads_path = resolve_local_input_path(get_field(fields, "dorado_reads_path"))
                outdir = resolve_output_dir(get_field(fields, "dorado_outdir"), runtime)
                outdir.mkdir(parents=True, exist_ok=True)
                sample_id = get_field(fields, "dorado_demux_name") or strip_all_suffixes(reads_path.name)
                job = make_job("dorado", sample_id, runtime, outdir, reads_path, fields)
                with JOBS_LOCK:
                    JOBS[job.id] = job
                write_job_state(job)
                start_job(job)
                self.send_json(job_payload(job), status=201)
            except Exception as exc:
                self.send_json({"error": str(exc)}, status=400)
            return

        if parsed.path == "/api/jobs/detect":
            try:
                length = int(self.headers.get("Content-Length", "0"))
                if length <= 0:
                    raise ValueError("Empty request")
                fields, _files = parse_multipart(self.rfile.read(length), self.headers.get("Content-Type", ""))

                runtime = choose_runtime(get_field(fields, "detect_runtime", DEFAULT_RUNTIME))
                sample_id = sanitize_id(get_field(fields, "sample_id"))
                if not sample_id:
                    raise ValueError("sample_id is required")
                reads_path = resolve_local_input_path(get_field(fields, "detect_reads_path"))
                outdir = resolve_output_dir(get_field(fields, "detect_outdir"), runtime)
                outdir.mkdir(parents=True, exist_ok=True)
                job = make_job("detect", sample_id, runtime, outdir, reads_path, fields)
                with JOBS_LOCK:
                    JOBS[job.id] = job
                write_job_state(job)
                start_job(job)
                self.send_json(job_payload(job), status=201)
            except Exception as exc:
                self.send_json({"error": str(exc)}, status=400)
            return

        if parsed.path == "/api/jobs":
            self.send_json({"error": "Use /api/jobs/dorado or /api/jobs/detect"}, status=400)
            return

        match = re.fullmatch(r"/api/jobs/([^/]+)/cancel", parsed.path)
        if match:
            job = JOBS.get(unquote(match.group(1)))
            if not job:
                self.send_error(HTTPStatus.NOT_FOUND)
                return
            cancel_job(job)
            self.send_json(job_payload(job))
            return

        self.send_error(HTTPStatus.NOT_FOUND)


def main() -> None:
    import argparse

    parser = argparse.ArgumentParser(description="Run the local web UI for the pathogen detection pipeline.")
    parser.add_argument("--host", default="127.0.0.1", help="Host/IP to bind")
    parser.add_argument("--port", type=int, default=8080, help="Port to bind")
    args = parser.parse_args()

    JOBS_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    url = f"http://{args.host}:{args.port}"
    print(f"[OK] Pathogen pipeline web UI is running: {url}")
    print("[INFO] Keep this terminal open while jobs are running.")

    server = ThreadingHTTPServer((args.host, args.port), Handler)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\n[INFO] Server stopped.")


if __name__ == "__main__":
    main()
