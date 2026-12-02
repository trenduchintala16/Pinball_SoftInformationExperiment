'''
PinballSoftRescue: upstream Pinball plus one post-pass "stage R" that
uses per-readout confidence-of-misread to resolve windows upstream
Pinball would forward.

The rescue targets and their derivation (done before this code was
written) live in docs/rescue_patterns.md. Summary: a real primitive
pattern P combined with a misread of one endpoint ancilla leaves one of
five two-flag residual shapes that no upstream primitive matches:

    R1 {bottom(t), top(t+1)}   diagonal pair, lower ancilla first
    R2 {top(t),    bottom(t+2)} diagonal pair, two rounds apart
    R3 {a(t),      a(t+2)}      same ancilla, two rounds apart
    R4 {c(t),      a(t)}        two rows apart (same column), same round
    R5 {c(t),      a(t+2)}      two rows apart, two rounds apart

Each shape implies a unique action (P's data correction on the shared
spatial edge for R1/R2, the hook pair for R4/R5, nothing for R3) and one
or two hypothesized misread readouts; the rescue fires only if the
hypothesized readout's confidence-of-misread exceeds `rescue_threshold`
(for R3, both of its two hypothesized misreads must exceed it). Stage R
runs once on the residual window after all standard stages: candidate
matches are collected pairwise over active flags and applied only when
no two matches share a flag (conflicted flags stay active and the window
is forwarded). `rescue_threshold = 1.0` disables stage R entirely and
reproduces upstream Pinball bit for bit (confidences are <= 0.5).
'''

import numpy as np

from src.predecoders import Pinball


def build_adjacency(distance):
    '''
    Precompute, from upstream index arithmetic, the diagonal-neighbor
    links (shared data qubit) and the hook links (two-row, same column;
    two corrected data qubits) between X-ancilla syndrome indices.

    Returns:
        (diag, hook): diag maps frozenset({a, b}) -> (data_qubit,),
        hook maps frozenset({c, a}) -> (q1, q2).
    '''
    num_rows = distance + 1
    num_cols = (distance - 1) // 2
    diag = {}
    hook = {}

    # Diagonal links: same arithmetic as Pinball._clear_bulk_data_errors
    for i in range(num_rows):
        if i % 2 == 0:
            continue
        for j in range(num_cols):
            for trial in range(4):
                if trial == 0:    # top right
                    pri, pci = i - 1, j + 1 - i % 2
                    dri, dci = i - 1, 2 * (j + 1) - i % 2
                elif trial == 1:  # bottom right
                    pri, pci = i + 1, j + 1 - i % 2
                    dri, dci = i, 2 * (j + 1) - i % 2
                elif trial == 2:  # bottom left
                    pri, pci = i + 1, j - i % 2
                    dri, dci = i, 2 * (j + 1) - i % 2 - 1
                else:             # top left
                    pri, pci = i - 1, j - i % 2
                    dri, dci = i - 1, 2 * (j + 1) - i % 2 - 1

                if not (0 <= pri < num_rows and 0 <= pci < num_cols):
                    continue
                if not (0 <= dri < distance and 0 <= dci < distance):
                    continue
                a = i * num_cols + j
                b = pri * num_cols + pci
                diag[frozenset((a, b))] = (dri * distance + dci,)

    # Hook links: same arithmetic as Pinball._clear_hook_errors
    for i in range(2, num_rows):
        for j in range(num_cols):
            a = i * num_cols + j
            c = (i - 2) * num_cols + j
            col = 2 * (j + 1) - i % 2 - 1
            hook[frozenset((c, a))] = ((i - 1) * distance + col,
                                       (i - 2) * distance + col)
    return diag, hook


class PinballSoftRescue(Pinball):
    '''
    Parameters:
        distance, batch_size: as upstream
        rescue_threshold (float): a rescue fires only when every required
            hypothesized misread readout has confidence-of-misread
            strictly above this value (OR across the two alternative
            single-misread hypotheses of R1/R2/R4/R5; AND across the two
            misreads of R3). 1.0 reproduces upstream Pinball exactly.
    '''

    def __init__(self, distance, batch_size, rescue_threshold=1.0):
        super().__init__(distance, batch_size)
        self.rescue_threshold = rescue_threshold
        self.num_syndrome_rows = distance + 1
        self.num_syndrome_cols = (distance - 1) // 2
        self._diag, self._hook = build_adjacency(distance)
        self._conf = None
        self.reset_log()

    def reset_log(self):
        # (shape, sites, hypothesized_misreads, corrected_qubits)
        self.rescues = []
        self.rescue_conflicts = 0

    def set_confidences(self, conf):
        '''conf[r, a]: confidence-of-misread of ancilla a, measurement
        round r (shape (d, num_syndromes)). None disables stage R.'''
        self._conf = conf

    # -- candidate enumeration -------------------------------------------

    def _conf_ok(self, a, t):
        c = self._conf
        if t < 0 or t >= c.shape[0]:
            return False
        return c[t, a] > self.rescue_threshold

    def _match(self, s1, s2):
        '''Test whether active flags s1=(r1,a1), s2=(r2,a2) form a rescue
        target whose confidence veto passes. Returns
        (shape, hypotheses, corrected) or None.'''
        (r1, a1), (r2, a2) = sorted((s1, s2))
        nc = self.num_syndrome_cols
        row1, row2 = a1 // nc, a2 // nc
        dr = r2 - r1

        if a1 == a2 and dr == 2:
            # R3 gap-timelike: misreads at (a, r1) AND (a, r1+1)
            if self._conf_ok(a1, r1) and self._conf_ok(a1, r1 + 1):
                return ("R3", ((a1, r1), (a1, r1 + 1)), ())
            return None

        key = frozenset((a1, a2))
        if key in self._diag:
            qubits = self._diag[key]
            if dr == 1 and row1 > row2:
                # R1 down-spacetime {bottom(r1), top(r1+1)}:
                # misread top@r1 (P1@r1) or bottom@r1 (P1@r1+1)
                top, bottom = a2, a1
                if self._conf_ok(top, r1) or self._conf_ok(bottom, r1):
                    return ("R1", ((top, r1), (bottom, r1)), qubits)
            elif dr == 2 and row1 < row2:
                # R2 gap-spacetime {top(r1), bottom(r1+2)}:
                # misread top@r1 or bottom@r1+1
                top, bottom = a1, a2
                if self._conf_ok(top, r1) or self._conf_ok(bottom, r1 + 1):
                    return ("R2", ((top, r1), (bottom, r1 + 1)), qubits)
            return None

        if key in self._hook:
            qubits = self._hook[key]
            c_idx, a_idx = (a1, a2) if row1 < row2 else (a2, a1)
            if dr == 0:
                # R4 vertical hook {c(t), a(t)}: misread c@t-1 or a@t
                if self._conf_ok(c_idx, r1 - 1) or self._conf_ok(a_idx, r1):
                    return ("R4", ((c_idx, r1 - 1), (a_idx, r1)), qubits)
            elif dr == 2:
                # R5 gap-hook. Upstream hook has the UPPER ancilla earlier
                # (c(r-1), a(r)); the residual {x(t), y(t+2)} rescues only
                # when the earlier flag is the upper ancilla:
                # misread c@t (P4={c(t+1),a(t+2)}) or a@t+1 (P4={c(t),a(t+1)})
                if a1 == c_idx:  # earlier flag must be the upper ancilla
                    if self._conf_ok(c_idx, r1) or self._conf_ok(a_idx, r1 + 1):
                        return ("R5", ((c_idx, r1), (a_idx, r1 + 1)), qubits)
            return None
        return None

    # -- decode ------------------------------------------------------------

    def decode_batch(self, syndrome_batch):
        batch_corrections, _ = super().decode_batch(syndrome_batch)

        if self._conf is not None and self.rescue_threshold < 0.5:
            self._stage_r(syndrome_batch, batch_corrections)

        batch_complex = np.any(syndrome_batch)
        return batch_corrections, batch_complex

    def _stage_r(self, syndrome_batch, corrections):
        rounds, _ = np.nonzero(syndrome_batch)
        if len(rounds) == 0 or len(rounds) > 64:
            return  # nothing to do, or far beyond any rescuable residual
        active = [(int(r), int(a)) for r, a in zip(*np.nonzero(syndrome_batch))]

        # Collect candidate matches pairwise
        candidates = []
        for i in range(len(active)):
            for j in range(i + 1, len(active)):
                m = self._match(active[i], active[j])
                if m is not None:
                    candidates.append((active[i], active[j]) + m)

        # Conflict filter: a flag may appear in at most one candidate
        from collections import Counter
        usage = Counter()
        for s1, s2, *_ in candidates:
            usage[s1] += 1
            usage[s2] += 1
        applied = 0
        for s1, s2, shape, hyps, qubits in candidates:
            if usage[s1] > 1 or usage[s2] > 1:
                self.rescue_conflicts += 1
                continue
            syndrome_batch[s1[0], s1[1]] ^= 1
            syndrome_batch[s2[0], s2[1]] ^= 1
            for q in qubits:
                corrections[q] ^= 1
            self.rescues.append((shape, (s1, s2), hyps, qubits))
            applied += 1
