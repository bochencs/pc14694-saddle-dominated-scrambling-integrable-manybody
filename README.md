# PC-14694: Saddle-Dominated Quantum Scrambling in an Interacting Integrable Many-Body Family

Complete affirmative resolution of **PC-14694** (*Saddle-dominated scrambling in interacting integrable many-body systems*).

## Main Result (`PROOF.md`)

We construct an explicit family of genuinely interacting, Liouville- and quantum-integrable many-body Hamiltonians with a growing number of dynamical pairs ($2 \le n \le t^{1/4}$, phase-space dimension $2n+2 \to \infty$ as $\hbar \to 0$), a full-dimensional positive nonstationary coherent-state mixture, and a bounded observable such that:

1. **Genuine Interaction & Integrability:** Every oscillator action modifies the barrier-crossing rate $\lambda(J)$ of the scattering coordinate, while the scattering energy $E$ modifies every oscillator frequency $\Omega_j(E, J)$ with strictly positive-definite frequency Jacobian $G$ and physical site-to-site excitation exchange. Nearby periodic orbits have action-dependent Floquet exponents $\lambda(\rho e_k) < 1$, obstructing even local smooth time-preserving decoupling into a free barrier plus oscillators.
2. **Exact Two-Sided Quantum OTOC Asymptotics:** Uniformly over $2 \le n \le t^{1/4}$ and $\sqrt{\log(1/\hbar)} \le t \le \frac{1}{100}\log(1/\hbar)$, the normalized squared commutator satisfies
   $$\hbar^{-2}\langle [A(t), B]^\dagger [A(t), B] \rangle = (D + o(1))\, e^t \prod_{j=1}^n (t d_j)^{-1}, \qquad D > 0, \quad \tfrac{1}{4} \le d_j \le \tfrac{1}{2}.$$
3. **Rare Saddle-Residence Dominance:** An explicit subset of preparation centers of probability $\exp(-t + o(t))$ that remains near the full equilibrium for time $t - O(\log t)$ carries a fraction $1 - o(1)$ of the entire quantum expectation, whereas trajectories failing any fixed small saddle-radius residence test incur a strict exponential gap.

## Contents

- `PROOF.md`: Complete, self-contained proof.
- `PC14694.lean`: Lean 4.35.0 / Mathlib v4.35.0 companion formalizing 8 core lemmas (`speed_identity`, `incoming_jacobian`, `initial_data`, `flow_system`, `stable_amplitude`, `action_tail`, `single_remainder`, `cube_remainder`) with `-DwarningAsError=true`, zero `sorry`, and standard axioms `[propext, Classical.choice, Quot.sound]` only.
- `verify_pc14694.py`: Standard-library offline verifier checking polynomial identities, 512 rational stable data, 512 action samples, 2,000 Weyl multiplier cases, scaled quadratures ($\tau = 10, 14, 18, 25$, matching $D e^\tau$ within $3\times 10^{-8}$), and negative controls.
- `outputs/verification_output.txt`: Recorded verification transcript.
- `trace/session_trace.jsonl` & `AI_TRAJECTORY.md`: Redacted chronological UTC session trajectory.
- `SHA256SUMS.txt`: File integrity manifest.

## Reproducibility

```sh
sh check_lean.sh
python3 -I -B verify_pc14694.py
shasum -a 256 -c SHA256SUMS.txt
```
