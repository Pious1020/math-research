#!/bin/sh
set -eu
base="$(cd "$(dirname "$0")" && pwd)"
tools="$base/../erdos470-tools"
export PATH="$tools/lean-4.33.1-darwin_aarch64/bin:$PATH"
export LEAN_PATH="$(cd "$tools/formal-conjectures" && lake env printenv LEAN_PATH):$base/lean"
exec lean -DwarningAsError=true "$@"
