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
    stdout: str
    stderr: str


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
        process = subprocess.run(
            [str(python), *test_args],
            cwd=checkout,
            capture_output=True,
            text=True,
            check=False,
        )
        return MutationResult(
            mutant.id,
            mutant.file,
            mutant.why,
            "killed" if process.returncode else "survived",
            process.returncode,
            process.stdout,
            process.stderr,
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
                "stdout": result.stdout,
                "stderr": result.stderr,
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
    results = [
        run_mutant(source, mutant, arguments.python.resolve(), ["-m", "unittest", "discover", "-s", "tests"])
        for mutant in mutants
    ]
    arguments.out.mkdir(parents=True, exist_ok=True)
    (arguments.out / "mutation_report.json").write_text(report_json(results))
    (arguments.out / "MUTATION.md").write_text(report_markdown(results))
    print(report_markdown(results))


if __name__ == "__main__":
    main()
