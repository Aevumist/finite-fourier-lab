#!/usr/bin/env python3
"""Record a new, fixed confirmation series after exact core-source recovery.

This script does not search, tune, or reuse lost measurements. It runs eighteen
serial proof processes and saves each completed report before starting another.
The required output is relative to the repository root (or absolute within it).
Its sibling OUTPUT.partial must be ignored by Git and must not already exist.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import statistics
import subprocess
import sys
import tempfile
from datetime import datetime, timezone


ROUNDS = 3
REPEATS = 5
SEED = 20261203
PROCESS_TIMEOUT_SECONDS = 180
CASES = (
    ("shared-powers-control-log16-t4", "shared-powers", "shared-powers", 16, 4),
    ("linear-passes-shared-log13-t1", "linear-passes", "shared-powers", 13, 1),
    ("linear-passes-shared-log13-t4", "linear-passes", "shared-powers", 13, 4),
    ("linear-passes-shared-log16-t1", "linear-passes", "shared-powers", 16, 1),
    ("linear-passes-shared-log16-t4", "linear-passes", "shared-powers", 16, 4),
    ("linear-passes-upstream-log16-t4", "linear-passes", "upstream", 16, 4),
)
PROOF_BYTES = {13: 113380, 16: 145764}
SAMPLE_FIELDS = (
    "baseline_warm_proof", "candidate_warm_proof",
    "baseline_cold_proof", "candidate_cold_proof",
    "baseline_warm_verification", "candidate_warm_verification",
    "baseline_cold_verification", "candidate_cold_verification",
)
REPORT_FIELDS = {
    "schema", "scope", "statement", "baseline", "candidate", "timing",
    "statistics", "memory", "os", "architecture", "rustc", "debug_assertions",
    "config", "proof_bytes", "exact_seal_match", "verified_all_samples",
    "warm_speedup", "cold_speedup", "candidate_cache_payload_bytes",
    *SAMPLE_FIELDS,
}
REQUIRED_SOURCES = {
    "Cargo.toml", "Cargo.lock", "integration/Cargo.toml", "integration/Cargo.lock",
    "integration/src/main.rs", "integration/src/hal.rs",
    "integration/src/linear.rs", "integration/src/bin/stark-profile.rs",
}


class ConfirmationError(RuntimeError):
    """An intentionally path-free error suitable for the public run record."""


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ConfirmationError(message)


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds").replace("+00:00", "Z")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for chunk in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def git(root: Path, *args: str) -> str:
    result = subprocess.run(
        ["git", "-C", str(root), *args], capture_output=True, check=False
    )
    require(result.returncode == 0, "Git provenance query failed")
    return result.stdout.decode("utf-8")


def source_snapshot(root: Path, script: Path, binary: Path) -> dict:
    tracked = set(git(root, "ls-files", "-z").split("\0")) - {""}
    sources = {
        name for name in tracked
        if name.endswith(".rs") or Path(name).name in {"Cargo.toml", "Cargo.lock"}
    }
    # Include recovered runtime files even before they have been added to Git.
    # The separate list makes that working-tree provenance explicit.
    sources |= REQUIRED_SOURCES
    hashes = {}
    for name in sorted(sources):
        path = root / name
        require(
            not path.is_symlink() and path.resolve().is_relative_to(root) and path.is_file(),
            "A required source is missing or is not a regular repository file",
        )
        hashes[name] = sha256(path)
    head = git(root, "rev-parse", "HEAD").strip()
    require(bool(re.fullmatch(r"[0-9a-f]{40}|[0-9a-f]{64}", head)), "Invalid Git object ID")
    require(binary.is_file() and not binary.is_symlink(), "Release executable is missing")
    return {
        "git_head": head,
        "source_sha256": hashes,
        "untracked_required_sources": sorted(REQUIRED_SOURCES - tracked),
        "script_sha256": sha256(script),
        "release_executable_sha256": sha256(binary),
    }


def configuration(case: tuple) -> dict:
    _, schedule, reference, log_n, threads = case
    return {
        "log_n": log_n, "repeats": REPEATS, "threads": threads,
        "seed": SEED, "schedule": schedule, "reference": reference,
    }


def validate_report(report: dict, case: tuple) -> None:
    require(isinstance(report, dict) and set(report) == REPORT_FIELDS, "Unexpected report fields")
    require(report["schema"] == "finite-fourier-lab/synthetic-stark-v3", "Unexpected report schema")
    require(report["config"] == configuration(case), "Report configuration does not match protocol")
    require(report["debug_assertions"] is False, "Proof executable is not a release build")
    require(report["exact_seal_match"] is True, "A proof differs from the independent upstream seal")
    require(report["verified_all_samples"] is True, "A proof failed independent verification")
    require(report["proof_bytes"] == PROOF_BYTES[case[3]], "Unexpected proof size")
    for key in ("os", "architecture"):
        require(
            isinstance(report[key], str) and re.fullmatch(r"[a-z0-9_]+", report[key]) is not None,
            "Invalid coarse platform metadata",
        )
    rustc = report["rustc"]
    require(
        rustc is None or (isinstance(rustc, str) and re.fullmatch(r"[A-Za-z0-9 .()+_-]+", rustc)),
        "Unexpected compiler metadata",
    )
    for key in SAMPLE_FIELDS:
        sample = report[key]
        values = sample["samples_ns"]
        require(
            isinstance(values, list) and len(values) == REPEATS
            and all(type(value) is int and value > 0 for value in values),
            "Invalid proof or verification sample count or duration",
        )
        ordered = sorted(values)
        require(sample["median_ns"] == ordered[2], "Incorrect reported median")
        require(sample["p10_ns"] == ordered[0], "Incorrect reported p10")
        require(sample["p90_ns"] == ordered[3], "Incorrect reported p90")
    for prefix, field in (("warm", "warm_speedup"), ("cold", "cold_speedup")):
        expected = report[f"baseline_{prefix}_proof"]["median_ns"] / report[f"candidate_{prefix}_proof"]["median_ns"]
        require(
            isinstance(report[field], (int, float))
            and abs(report[field] - expected) <= abs(expected) * 1e-12,
            "Incorrect reported speedup",
        )


def checkpoint(path: Path, document: dict) -> None:
    encoded = json.dumps(document, indent=2, allow_nan=False) + "\n"
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(
            mode="w", encoding="utf-8", dir=path.parent,
            prefix=f".{path.name}.", suffix=".tmp", delete=False,
        ) as destination:
            temporary = Path(destination.name)
            destination.write(encoded)
            destination.flush()
            os.fsync(destination.fileno())
        os.replace(temporary, path)
        require(json.loads(path.read_text(encoding="utf-8")) == document, "Checkpoint readback failed")
    finally:
        if temporary is not None and temporary.exists():
            temporary.unlink()


def proof_counts(processes: list[dict]) -> dict:
    timed = len(processes) * 4 * REPEATS
    oracle = len(processes)
    warmups = sum(1 if item["report"]["config"]["reference"] == "upstream" else 2 for item in processes)
    return {
        "timed_proofs": timed,
        "upstream_oracle_proofs": oracle,
        "other_warmup_proofs": warmups,
        "oracle_and_warmup_proofs": oracle + warmups,
        "total_verified_proofs": timed + oracle + warmups,
    }


def summarize(processes: list[dict]) -> list[dict]:
    summaries = []
    for case in CASES:
        selected = sorted(
            (item for item in processes if item["case_id"] == case[0]),
            key=lambda item: item["round"],
        )
        require(len(selected) == ROUNDS, "Incomplete final case")
        summary = {"case_id": case[0], "config": configuration(case), "proof_bytes": PROOF_BYTES[case[3]]}
        for label, prefix in (("warm", "warm"), ("fresh_hal", "cold")):
            pairs = []
            for item in selected:
                reference = item["report"][f"baseline_{prefix}_proof"]["median_ns"]
                candidate = item["report"][f"candidate_{prefix}_proof"]["median_ns"]
                pairs.append({
                    "round": item["round"], "position": item["position"],
                    "reference_median_ns": reference, "candidate_median_ns": candidate,
                    "saved_ns": reference - candidate, "ratio": candidate / reference,
                })
            ratios = [pair["ratio"] for pair in pairs]
            median = statistics.median(ratios)
            actual_pair = sorted(pairs, key=lambda pair: (pair["ratio"], pair["round"]))[1]
            require(actual_pair["ratio"] == median, "Median pair mismatch")
            summary[label] = {
                "process_ratios": ratios, "median_ratio": median,
                "ratio_range": [min(ratios), max(ratios)],
                "median_time_reduction_percent": 100 * (1 - median),
                "median_speedup": 1 / median, "actual_median_ratio_pair": actual_pair,
            }
        summary["proof_counts"] = proof_counts(selected)
        summaries.append(summary)
    return summaries


def run(output_argument: Path) -> None:
    script = Path(__file__).resolve()
    root = script.parent.parent
    requested = output_argument if output_argument.is_absolute() else root / output_argument
    require(not os.path.lexists(requested), "Output already exists; choose a new output")
    output = requested.resolve()
    require(output.is_relative_to(root) and output.parent.is_dir(), "Output must have an existing repository parent")
    partial = output.with_name(output.name + ".partial")
    require(not os.path.lexists(partial), "Partial output already exists; preserve it and choose a new output")
    relative_partial = partial.relative_to(root).as_posix()
    tracked = set(git(root, "ls-files", "-z").split("\0"))
    require(relative_partial not in tracked, "Partial output must not be tracked")
    ignored = subprocess.run(
        ["git", "-C", str(root), "check-ignore", "--quiet", "--no-index", "--", relative_partial],
        capture_output=True, check=False,
    )
    require(ignored.returncode == 0, "OUTPUT.partial must be ignored by the repository")
    binary = root / "integration/target/release/finite-fourier-stark"
    original = source_snapshot(root, script, binary)
    orders = [CASES[round_index:] + CASES[:round_index] for round_index in range(ROUNDS)]
    document = {
        "schema": "finite-fourier-lab/linear-passes-confirmation-v1",
        "status": "in_progress", "started_at_utc": utc_now(), "finished_at_utc": None,
        "evidence_origin": "NEW evidence recorded after exact core-source recovery. Old raw measurements are unavailable and are not included, reconstructed, or reused in this dataset.",
        "scope": "Complete public synthetic core STARK proofs; conventional linear kernels. No paper-derived saving, zkVM, application, recursion, Groth16, proof-size reduction, or hardware-independent speed claim.",
        "source_identity": "Source hashes identify measured working-tree bytes; Git HEAD records ancestry and may precede uncommitted recovered source. Script and executable have independent hashes.",
        "protocol": {
            "rounds": ROUNDS, "processes_per_round": len(CASES), "expected_processes": 18,
            "paired_samples_per_warm_or_fresh_group": REPEATS, "seed": SEED,
            "cases": [{"case_id": case[0], "config": configuration(case)} for case in CASES],
            "round_orders": [[case[0] for case in order] for order in orders],
            "execution": "Serial processes; rotate case order by one position each round. The executable alternates candidate/reference order within each warm and fresh-HAL group. No search, tuning, early success stopping, or favorable-sample selection.",
            "statistics": "Candidate/reference median proof-time ratio within each process, followed by median and descriptive range of three process ratios. Ranges are not confidence intervals. Actual median-ratio pairs use one real process, never separately aggregated durations. Fresh HAL does not mean flushed CPU caches. Self-control measures noise, not an optimization.",
        },
        "provenance": original, "platform": None, "processes": [],
        "completed_processes": 0, "proof_counts": proof_counts([]),
        "source_and_binary_checks_after_processes": 0,
    }
    # Claim the partial name exclusively before any measurements.
    with partial.open("x", encoding="utf-8"):
        pass
    checkpoint(partial, document)
    try:
        with tempfile.TemporaryDirectory(prefix="finite-fourier-confirm-") as temporary:
            for round_index, order in enumerate(orders, 1):
                for position, case in enumerate(order, 1):
                    require(source_snapshot(root, script, binary) == original, "Source or executable changed before a process")
                    raw_path = Path(temporary) / f"round-{round_index}-case-{position}.json"
                    config = configuration(case)
                    command = [str(binary)]
                    for flag, key in (("--log", "log_n"), ("--threads", "threads"), ("--repeats", "repeats"), ("--seed", "seed"), ("--schedule", "schedule"), ("--reference", "reference")):
                        command.extend([flag, str(config[key])])
                    command.extend(["--output", str(raw_path)])
                    started = utc_now()
                    result = subprocess.run(
                        command, cwd=root, capture_output=True, check=False,
                        timeout=PROCESS_TIMEOUT_SECONDS,
                    )
                    require(result.returncode == 0, f"Proof process failed: round {round_index}, case {case[0]}, exit {result.returncode}")
                    require(not result.stdout.strip(), "Unexpected stdout from file-output proof process")
                    report = json.loads(raw_path.read_text(encoding="utf-8"))
                    validate_report(report, case)
                    require(source_snapshot(root, script, binary) == original, "Source or executable changed during a process")
                    platform = {key: report[key] for key in ("os", "architecture")}
                    if document["platform"] is None:
                        document["platform"] = platform
                    require(document["platform"] == platform, "Coarse platform metadata changed")
                    document["processes"].append({
                        "round": round_index, "position": position, "case_id": case[0],
                        "started_at_utc": started, "finished_at_utc": utc_now(), "report": report,
                    })
                    document["completed_processes"] = len(document["processes"])
                    document["proof_counts"] = proof_counts(document["processes"])
                    document["source_and_binary_checks_after_processes"] += 1
                    checkpoint(partial, document)
                    print(f"Verified and saved process {document['completed_processes']}/18: {case[0]}", flush=True)
        require(source_snapshot(root, script, binary) == original, "Source or executable changed before finalization")
        require(document["completed_processes"] == 18, "Incomplete process series")
        require(document["proof_counts"] == {
            "timed_proofs": 360, "upstream_oracle_proofs": 18, "other_warmup_proofs": 33,
            "oracle_and_warmup_proofs": 51, "total_verified_proofs": 411,
        }, "Unexpected complete-proof accounting")
        document["case_summaries"] = summarize(document["processes"])
        document["status"] = "complete"
        document["finished_at_utc"] = utc_now()
        checkpoint(partial, document)
        # The sibling hard link publishes verified bytes atomically, refusing
        # overwrite even if another process created the final name meanwhile.
        os.link(partial, output)
        require(json.loads(output.read_text(encoding="utf-8")) == document, "Final output readback failed")
    except BaseException as error:
        document["status"] = "interrupted" if isinstance(error, KeyboardInterrupt) else "failed"
        document["finished_at_utc"] = utc_now()
        document["failure"] = str(error) if isinstance(error, ConfirmationError) else type(error).__name__
        checkpoint(partial, document)
        raise
    print(json.dumps({
        "status": "complete", "output": output.relative_to(root).as_posix(),
        "processes": 18, "proof_counts": document["proof_counts"],
    }, sort_keys=True))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True, help="New aggregate JSON; its sibling .partial must be gitignored")
    args = parser.parse_args()
    try:
        run(args.output)
    except ConfirmationError as error:
        print(f"confirm_linear_passes: {error}", file=sys.stderr)
        return 1
    except KeyboardInterrupt:
        print("confirm_linear_passes: interrupted; completed reports remain in the partial file", file=sys.stderr)
        return 130
    except Exception as error:
        # Exception messages from the OS or subprocess may contain local paths.
        print(f"confirm_linear_passes: {type(error).__name__}; inspect the preserved partial file", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
