'''
Fully detailed instrumentation of Pinball for the phase-2 wrong-window
autopsy: every primitive firing is logged with the syndromes it consumed
(as (round, syndrome_index) detector sites), the data qubits it corrected,
and the primitive type. The decode logic re-states the upstream loops
verbatim (upstream files are not edited); equivalence with upstream
Pinball is enforced by tests/test_detailed_equivalence.py on sampled
windows.

Firing record: (primitive, consumed, corrected)
    primitive (str): one of "timelike", "space_bulk", "space_edge",
                     "spacetime", "hook"
    consumed (tuple[(round, syndrome_index), ...]): detector sites whose
                     bits this firing cleared (for space_bulk the pair is
                     in the same round; for timelike/spacetime/hook the
                     two sites are in different rounds)
    corrected (tuple[int, ...]): data-qubit indices XOR-corrected

DetailedPinball also supports an optional *edge gate* (Part A): the edge
primitive fires on an isolated flag at detector site (r, a) only if the
flag's own readout looks confident, |z[r, a]| > edge_z_threshold (the
flag is then believed to be a real detection rather than fallout from a
misread). Detector round R = num_rounds (derived from data-qubit
readouts, no single ancilla measurement) is never gated. The default
threshold 0 (|z| > 0 always true) reproduces upstream behavior.
'''

import numpy as np

from src.predecoders import Pinball


class DetailedPinball(Pinball):

    def __init__(self, distance, batch_size, edge_z_threshold=0.0,
                 bulk_z_threshold=0.0):
        super().__init__(distance, batch_size)
        self.edge_z_threshold = edge_z_threshold
        self.bulk_z_threshold = bulk_z_threshold
        self._absz = None  # (num_meas_rounds, num_syndromes) |z| array
        self.reset_log()

    def set_absz(self, absz):
        '''Per-shot |z| of every ancilla readout (for the edge gate).'''
        self._absz = absz

    def reset_log(self):
        self.firings = []

    # -- edge gate -------------------------------------------------------

    def _edge_allows(self, det_round, syndrome_index):
        if self.edge_z_threshold <= 0.0 or self._absz is None:
            return True
        # det_round indexes detector rounds; ancilla measurement rounds
        # run 0..num_meas_rounds-1. The final detector round comes from
        # data-qubit readouts and is never gated.
        if det_round >= self._absz.shape[0]:
            return True
        return self._absz[det_round, syndrome_index] > self.edge_z_threshold

    def _bulk_allows(self, det_round, a, b):
        '''Bulk space-like gate: both consumed flags' readouts must look
        confident. Threshold 0 (default) reproduces upstream.'''
        if self.bulk_z_threshold <= 0.0 or self._absz is None:
            return True
        if det_round >= self._absz.shape[0]:
            return True
        return (self._absz[det_round, a] > self.bulk_z_threshold and
                self._absz[det_round, b] > self.bulk_z_threshold)

    # -- decode loop with round tracking ---------------------------------

    def decode_batch(self, syndrome_batch):
        assert (syndrome_batch.shape[0] == self.batch_size)

        batch_corrections = np.zeros(self.num_data_qubits, dtype=np.uint8)
        prev_syndrome = np.zeros(syndrome_batch.shape[1], dtype=np.uint8)

        for i, curr_syndrome in enumerate(syndrome_batch):
            self._pair_index = i
            (corrections, _) = self.decode(prev_syndrome, curr_syndrome)
            batch_corrections ^= corrections
            prev_syndrome = curr_syndrome

        self._edge_round = self.batch_size - 1
        self._clear_edge_data_errors(syndrome_batch[-1], batch_corrections)

        batch_complex = np.any(syndrome_batch)
        return batch_corrections, batch_complex

    def decode(self, prev_syndrome, curr_syndrome):
        corrections = np.zeros(self.distance * self.distance, dtype=np.uint8)

        self._clear_measurement_errors(prev_syndrome, curr_syndrome)
        self._clear_bulk_data_errors(curr_syndrome, corrections)
        self._clear_spacetime_errors(prev_syndrome, curr_syndrome, corrections)
        self._clear_hook_errors(prev_syndrome, curr_syndrome, corrections)
        self._edge_round = self._pair_index - 1
        self._clear_edge_data_errors(prev_syndrome, corrections)

        return (corrections, 0)

    # -- primitives, upstream logic + logging ----------------------------

    def _clear_measurement_errors(self, prev_syndrome, curr_syndrome):
        r = self._pair_index - 1  # prev_syndrome is detector round r
        for inx in range(self.num_syndromes):
            andval = curr_syndrome[inx] & prev_syndrome[inx]
            if andval:
                curr_syndrome[inx] ^= andval
                prev_syndrome[inx] ^= andval
                self.firings.append(
                    ("timelike", ((r, inx), (r + 1, inx)), ()))

    def _clear_bulk_data_errors(self, syndrome, corrections):
        r = self._pair_index  # operates on curr_syndrome = round r
        for trial in range(4):
            for i in range(self.num_syndrome_rows):
                for j in range(self.num_syndrome_cols):
                    if (i % 2 == 0):
                        continue
                    if (trial == 0):
                        parity_row_index = i - 1
                        parity_col_index = j + 1 - i % 2
                        data_row_index = i - 1
                        data_col_index = 2 * (j + 1) - i % 2
                    elif (trial == 1):
                        parity_row_index = i + 1
                        parity_col_index = j + 1 - i % 2
                        data_row_index = i
                        data_col_index = 2 * (j + 1) - i % 2
                    elif (trial == 2):
                        parity_row_index = i + 1
                        parity_col_index = j - i % 2
                        data_row_index = i
                        data_col_index = 2 * (j + 1) - i % 2 - 1
                    else:
                        parity_row_index = i - 1
                        parity_col_index = j - i % 2
                        data_row_index = i - 1
                        data_col_index = 2 * (j + 1) - i % 2 - 1

                    center_inx = (i * self.num_syndrome_cols) + j
                    neighbor_inx = (parity_row_index * self.num_syndrome_cols
                                    ) + parity_col_index
                    data_inx = (data_row_index * self.distance
                                ) + data_col_index

                    value1 = syndrome[center_inx]
                    if 0 <= parity_row_index < self.num_syndrome_rows and \
                       0 <= parity_col_index < self.num_syndrome_cols:
                        value2 = syndrome[neighbor_inx]
                    else:
                        value2 = 0

                    if (0 <= data_row_index < self.distance and
                            0 <= data_col_index < self.distance and
                            value2 != 0):
                        andval = value1 & value2
                        if andval and not self._bulk_allows(
                                r, center_inx, neighbor_inx):
                            continue
                        corrections[data_inx] ^= andval
                        syndrome[center_inx] ^= andval
                        syndrome[neighbor_inx] ^= andval
                        if andval:
                            self.firings.append(
                                ("space_bulk",
                                 ((r, center_inx), (r, neighbor_inx)),
                                 (data_inx,)))

    def _clear_edge_data_errors(self, syndrome, corrections):
        r = self._edge_round  # detector round this syndrome array holds
        # Leftmost column of data qubits
        for i in range(self.num_syndrome_rows):
            if (i % 2 == 0):
                continue
            j = 0
            center_inx = i * self.num_syndrome_cols + j
            value1 = syndrome[center_inx]
            if value1 and self._edge_allows(r, center_inx):
                data_col_index = 0
                data_row_index = i - 1
                data_inx = (data_row_index * self.distance) + data_col_index
                corrections[data_inx] ^= 1
                syndrome[center_inx] ^= 1
                self.firings.append(
                    ("space_edge", ((r, center_inx),), (data_inx,)))

        # Rightmost column of data qubits
        for i in range(self.num_syndrome_rows):
            if (i % 2 == 1):
                continue
            j = self.num_syndrome_cols - 1
            center_inx = i * self.num_syndrome_cols + j
            value1 = syndrome[center_inx]
            if value1 and self._edge_allows(r, center_inx):
                data_col_index = self.distance - 1
                data_row_index = i
                data_inx = (data_row_index * self.distance) + data_col_index
                corrections[data_inx] ^= 1
                syndrome[center_inx] ^= 1
                self.firings.append(
                    ("space_edge", ((r, center_inx),), (data_inx,)))

    def _clear_spacetime_errors(self, prev_syndrome, curr_syndrome,
                                corrections):
        r = self._pair_index  # curr_syndrome round; prev is r-1
        for trial in range(2):
            for i in range(self.num_syndrome_rows):
                for j in range(self.num_syndrome_cols):
                    if trial == 0:
                        parity_row_index = i - 1
                        parity_col_index = j + 1 - i % 2
                        data_row_index = i - 1
                        data_col_index = 2 * (j + 1) - i % 2
                    else:
                        parity_row_index = i - 1
                        parity_col_index = j - i % 2
                        data_row_index = i - 1
                        data_col_index = 2 * (j + 1) - i % 2 - 1

                    center_inx = (i * self.num_syndrome_cols) + j
                    neighbor_inx = (parity_row_index * self.num_syndrome_cols
                                    ) + parity_col_index
                    data_inx = (data_row_index * self.distance
                                ) + data_col_index

                    value1 = curr_syndrome[center_inx]
                    if 0 <= parity_row_index < self.num_syndrome_rows and \
                       0 <= parity_col_index < self.num_syndrome_cols:
                        value2 = prev_syndrome[neighbor_inx]
                    else:
                        value2 = 0

                    if (0 <= data_row_index < self.distance and
                            0 <= data_col_index < self.distance and
                            value2 != -1):
                        andval = value1 & value2
                        corrections[data_inx] ^= andval
                        curr_syndrome[center_inx] ^= andval
                        prev_syndrome[neighbor_inx] ^= andval
                        if andval:
                            self.firings.append(
                                ("spacetime",
                                 ((r - 1, neighbor_inx), (r, center_inx)),
                                 (data_inx,)))

    def _clear_hook_errors(self, prev_syndrome, curr_syndrome, corrections):
        r = self._pair_index
        for i in range(2, self.num_syndrome_rows):
            for j in range(self.num_syndrome_cols):
                curr_val = curr_syndrome[i * self.num_syndrome_cols + j]
                prev_val = prev_syndrome[(i - 2) * self.num_syndrome_cols + j]
                andval = curr_val & prev_val

                curr_syndrome[i * self.num_syndrome_cols + j] ^= andval
                prev_syndrome[(i - 2) * self.num_syndrome_cols + j] ^= andval

                col = 2 * (j + 1) - i % 2 - 1
                corrections[(i - 1) * self.distance + col] ^= andval
                corrections[(i - 2) * self.distance + col] ^= andval
                if andval:
                    self.firings.append(
                        ("hook",
                         ((r - 1, (i - 2) * self.num_syndrome_cols + j),
                          (r, i * self.num_syndrome_cols + j)),
                         ((i - 1) * self.distance + col,
                          (i - 2) * self.distance + col)))
