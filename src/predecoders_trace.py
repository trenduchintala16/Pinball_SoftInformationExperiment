'''
Predecoders fed by the trace-readout pipeline (phase 4).

- Upstream Pinball (src/predecoders.Pinball) is used unchanged. It sees the
  syndromes built from a discriminator's hard bits, so fewer misreads alone
  can raise its coverage.
- PinballSoftRescue (stage R, src/predecoders_rescue.py) is used unchanged,
  with confidence-of-misread from the chosen discriminator.
- PinballHeraldRescue (new): stage R in which a readout carrying a decay
  herald counts as a hypothesized misread *regardless of its confidence
  value*. A readout passes the veto if conf > threshold OR herald.
  `rescue_threshold = 1.0` with heralds off reproduces upstream exactly
  (pytest).
'''

import numpy as np

from src.predecoders_rescue import PinballSoftRescue


class PinballHeraldRescue(PinballSoftRescue):
    def __init__(self, distance, batch_size, rescue_threshold=1.0,
                 use_herald=True):
        super().__init__(distance, batch_size, rescue_threshold)
        self.use_herald = use_herald
        self._herald = None

    def set_heralds(self, herald):
        '''herald[r, a]: decay herald of ancilla a, measurement round r
        (shape (rounds, num_syndromes)); None disables.'''
        self._herald = herald

    def _conf_ok(self, a, t):
        c = self._conf
        if t < 0 or t >= c.shape[0]:
            return False
        if self.use_herald and self._herald is not None and \
                self._herald[t, a]:
            return True
        return c[t, a] > self.rescue_threshold

    def _active(self):
        herald_on = (self.use_herald and self._herald is not None
                     and bool(np.any(self._herald)))
        return self._conf is not None and (self.rescue_threshold < 0.5
                                           or herald_on)

    def decode_batch(self, syndrome_batch):
        from src.predecoders import Pinball
        batch_corrections, _ = Pinball.decode_batch(self, syndrome_batch)
        if self._active():
            self._stage_r(syndrome_batch, batch_corrections)
        return batch_corrections, np.any(syndrome_batch)

    def run_stage(self, residual, corrections):
        '''Stage R/HR on an upstream residual in place (no-op if
        inactive).'''
        if self._active():
            self._stage_r(residual, corrections)


def observable_logical_error(distance, corrections, observable_flip):
    '''The criterion Pinball.is_logical_error implements: parity of the
    corrections on the left data column vs Stim's observable flip.'''
    pred = np.bitwise_xor.reduce(
        corrections[[i * distance for i in range(distance)]])
    return bool(pred != observable_flip)
