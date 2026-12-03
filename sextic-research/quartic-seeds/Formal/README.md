# Verifying the Lean proofs

Use the Left to Solve Lean 4.33.1 environment with its pinned mathlib. Start in the project that contains the Lake manifest. Set `src` to the absolute path of this directory.

```sh
src=/absolute/path/to/quartic-seeds/Formal
lake env bash -c '
  set -eu
  cd "$1"
  out=$(mktemp -d)
  export LEAN_PATH="$out:$LEAN_PATH"
  lean -o "$out/ModEight.olean" ModEight.lean
  lean -o "$out/QuarticSeed.olean" QuarticSeed.lean
  lean -o "$out/FourQuartic.olean" FourQuartic.lean
  lean NoQuarticSubset.lean
' bash "$src"
```

The three-input theorem handles the two missing entries even if they are arbitrary rational squares. The four-input theorem handles a missing rational sixth power. The subset theorem uses the positive integer hypotheses of the original problem, and allows repeated bases. Clearing denominators yields the positive rational version of the subset statement.
