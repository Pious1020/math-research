#!/bin/sh
# Fresh full proof. All inputs are regenerated in a temporary directory.
set -eu
here=$(cd "$(dirname "$0")" && pwd)
base=$(cd "$here/../.." && pwd)
toolsdir="$base/../erdos470-tools"
export PATH="${LEAN_BIN:-$toolsdir/lean-4.33.1-darwin_aarch64/bin}:$PATH"
mathlib=${MATHLIB_PROJECT:-"$toolsdir/formal-conjectures"}
libraries=$(cd "$mathlib" && lake env printenv LEAN_PATH)
# lake env may include paths relative to the Lake workspace
libraries=$(python3 -c 'from pathlib import Path;import os,sys
print(os.pathsep.join(str((Path(sys.argv[1])/x).resolve()) for x in sys.argv[2].split(os.pathsep) if x))' "$mathlib" "$libraries")
export LEAN_NAT_MAX_SIZE=1000000000
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
mkdir -p "$tmp/five/03-graham/formal" "$tmp/five/lean"
cd "$tmp/five/03-graham/formal"
for f in GrahamDefs Normalize Forbidden Residues Pairs Ticket Numbers Criterion Graham; do
  cp "$here/$f.lean" .
done
cp "$here/factorial.py" "$here/pack.py" "$here/standalone.py" "$here/check_batches.py" .
cp "$here/../prime-cover.bin.gz" ..
cat > lean-local <<'EOS'
#!/bin/sh
set -eu
export LEAN_PATH="$PWD"
exec lean -j1 -DwarningAsError=true "$@"
EOS
chmod +x lean-local
export LEAN_PATH="$libraries:$PWD"
check_mathlib() {
    echo "Checking $1"
    lean -j2 -DwarningAsError=true -o "$1.olean" "$1.lean"
}
lean --version
python3 factorial.py
python3 pack.py
python3 standalone.py
cmp ../../lean/GrahamFinite.lean "$base/lean/GrahamFinite.lean"
for f in Ticket Numbers Factorial; do
    echo "Checking $f"
    ./lean-local -o "$f.olean" "$f.lean"
done
for f in GrahamDefs Normalize Forbidden Residues Pairs Criterion; do check_mathlib "$f"; done
python3 -u check_batches.py --workers "${WORKERS:-2}"
check_mathlib Graham > final.log
cat final.log
grep -Fx "'GrahamProof.graham_finite' depends on axioms: [propext, Classical.choice, Quot.sound]" final.log
echo "PASS clean build"
