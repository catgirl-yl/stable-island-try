#!/usr/bin/env bash
set -euo pipefail

DIR="$(cd "$(dirname "$0")" && pwd)"
cd "$DIR"

echo "=== Lean toolchain ==="
lean --version
lake --version

echo "=== Checking for forbidden 'sorry' / custom 'axiom' declarations ==="
if grep -rnE '^\s*(axiom|unsafe|implemented_by)\b|:\=\s*(sorry|admit)\b|\bby\s+(sorry|admit)\b' IslandOfStability.lean BarrierPhaseTransition.lean ExtendedSuperheavy.lean CausalChain.lean; then
  echo "ERROR: Found forbidden declaration!"
  exit 1
fi
echo "OK: no sorry, admit, unsafe, or custom axiom declarations found."

echo "=== Building Lean 4 libraries ==="
lake build

echo "=== Auditing theorem axioms ==="
lake env lean VerifyAxioms.lean | tee AXIOMS_REPORT.txt

if grep -qE 'sorryAx|Lean\.ofReduceBool|Lean\.trustCompiler' AXIOMS_REPORT.txt; then
  echo "ERROR: Unexpected axiom detected in kernel audit!"
  exit 1
fi
COUNT=$(grep -cE "^'.*' (depends on axioms|does not depend on any axioms)" AXIOMS_REPORT.txt)
echo "=== Audit passed: ${COUNT} theorems verified (0 sorryAx, 0 custom axioms) ==="
