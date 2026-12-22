"""Build the self-contained Lean proof from its separately tested sections."""
from pathlib import Path
base=Path(__file__).resolve().parent
names='Core Layer Accounting Cut Spectral Inertia Projection Bounds Main'.split()
sources=[(base/f'{name}.lean').read_text().splitlines() for name in names]
imports=list(dict.fromkeys(line for lines in sources for line in lines if line.startswith('import Mathlib.')))
parts=['\n'.join(imports), '''/-!
# Brouwer’s Laplacian inequality

For every finite simple graph, every sum of k Laplacian eigenvalues counted
with multiplicity is at most the number of edges plus (k+1 choose 2).
The main results are `BrouwerIntegral.brouwer` in sorted order,
`BrouwerIntegral.brouwer_selection` for arbitrary index sets and
`BrouwerIntegral.projection_remainder` for centered projections.

The proof uses the cut idea from Kothari and Tudose, arXiv 2606.12197,
together with a finite minimization over graphs and spectral selections.
No prior eigenvalue inequality for split graphs is assumed.
-/
'''.rstrip()]
for lines in sources:
    parts.append('\n'.join(l for l in lines if not l.startswith('import ')).strip())
(base.parent.parent/'lean'/'BrouwerFull.lean').write_text('\n\n'.join(parts)+'\n')
