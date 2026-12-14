from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path


EXCLUDED_NAMES = {".git", ".venv", "__pycache__", ".pytest_cache", ".mypy_cache", ".ruff_cache"}


@dataclass(frozen=True)
class Mutant:
    id: str
    file: str
    old: str
    new: str
    why: str


@dataclass(frozen=True)
class MutationResult:
    id: str
    file: str
    why: str
    status: str
    returncode: int
    failed_tests: list[str]


def load_mutants(path: Path) -> list[Mutant]:
    content = json.loads(path.read_text())
    if not isinstance(content, list):
        raise ValueError("Mutant definitions must be a JSON list")
    return [Mutant(**item) for item in content]


def ignored_names(directory: str, names: list[str]) -> set[str]:
    current = Path(directory)
    ignored = {name for name in names if name in EXCLUDED_NAMES}
    if current.name == "data" and "raw" in names:
        ignored.add("raw")
    return ignored


def copy_checkout(source: Path, destination: Path) -> None:
    shutil.copytree(source, destination, ignore=ignored_names, symlinks=True)


def apply_mutant(checkout: Path, mutant: Mutant) -> None:
    source = checkout / mutant.file
    original = source.read_text()
    count = original.count(mutant.old)
    if count != 1:
        raise ValueError(f"{mutant.id}: expected old string exactly once in {mutant.file}, found {count}")
    source.write_text(original.replace(mutant.old, mutant.new, 1))


def verify_unmutated_tests_pass(source: Path, python: Path, test_args: list[str]) -> None:
    with tempfile.TemporaryDirectory(prefix="mutation-unmutated-") as temporary:
        checkout = Path(temporary) / "checkout"
        copy_checkout(source, checkout)
        process = run_tests(checkout, python, test_args)
    if process.returncode:
        raise RuntimeError(f"Tests fail without any mutation:\n{process.stderr}")


def run_tests(checkout: Path, python: Path, test_args: list[str]) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [str(python), *test_args],
        cwd=checkout,
        capture_output=True,
        text=True,
        check=False,
    )


def failed_tests(stderr: str) -> list[str]:
    return [line for line in stderr.splitlines() if line.startswith(("FAIL: ", "ERROR: "))]


def run_mutant(
    source: Path,
    mutant: Mutant,
    python: Path,
    test_args: list[str],
) -> MutationResult:
    with tempfile.TemporaryDirectory(prefix=f"mutation-{mutant.id}-") as temporary:
        checkout = Path(temporary) / "checkout"
        copy_checkout(source, checkout)
        apply_mutant(checkout, mutant)
        process = run_tests(checkout, python, test_args)
        return MutationResult(
            mutant.id,
            mutant.file,
            mutant.why,
            "killed" if process.returncode else "survived",
            process.returncode,
            failed_tests(process.stderr),
        )


def report_json(results: list[MutationResult]) -> str:
    payload = {
        "mutants": [
            {
                "id": result.id,
                "file": result.file,
                "why": result.why,
                "status": result.status,
                "returncode": result.returncode,
                "failed_tests": result.failed_tests,
            }
            for result in results
        ],
        "summary": {
            "total": len(results),
            "killed": sum(result.status == "killed" for result in results),
            "survived": sum(result.status == "survived" for result in results),
        },
    }
    return json.dumps(payload, indent=2, ensure_ascii=False) + "\n"


def report_markdown(results: list[MutationResult]) -> str:
    lines = ["# Mutation check", "", "| ID | File | Result | Why |", "|---|---|---|---|"]
    lines.extend(
        f"| {result.id} | `{result.file}` | {result.status} | {result.why.replace('|', '\\|')} |"
        for result in results
    )
    lines.extend(
        [
            "",
            f"Killed: {sum(result.status == 'killed' for result in results)}; "
            f"survived: {sum(result.status == 'survived' for result in results)}.",
            "",
        ]
    )
    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--python", type=Path, default=Path(".venv/bin/python"))
    parser.add_argument("--mutants", type=Path, default=Path("tests/mutants.json"))
    parser.add_argument("--out", type=Path, default=Path("data/results/mutation"))
    arguments = parser.parse_args()
    source = Path.cwd().resolve()
    mutants = load_mutants(source / arguments.mutants)
    python = arguments.python.absolute()
    test_args = ["-m", "unittest", "discover", "-s", "tests"]
    verify_unmutated_tests_pass(source, python, test_args)
    results = [run_mutant(source, mutant, python, test_args) for mutant in mutants]
    arguments.out.mkdir(parents=True, exist_ok=True)
    (arguments.out / "mutation_report.json").write_text(report_json(results))
    (arguments.out / "MUTATION.md").write_text(report_markdown(results))
    print(report_markdown(results))


if __name__ == "__main__":
    main()
