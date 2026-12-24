"""The replica supply rule of S6d in the forest and pool evaluations of the earlier steps.

At the supply node the earlier code puts D / a_hat across the PCM. For a nonlinear read the voltage is now V*, with
a_hat s(V*) = s(D) for a replica at 12.5 uS (S6d). The code takes the drift factor as an argument, so V* is passed to it
as a_hat = D / V*. The input remap and the linear read are unchanged.
"""
from __future__ import annotations

from contextlib import contextmanager

from pcm_acam.pcm_iv import replica_vt

_READ = [None]                                # read law of the row circuits that ask for the node setting themselves


def factor(d_v: float, node: str, a_hat: float, read) -> float:
    """The drift factor that puts the replica voltage across the PCM."""
    return a_hat if node != "supply" or read is None else d_v / replica_vt(d_v, a_hat, read[0])


@contextmanager
def reading(read):
    old, _READ[0] = _READ[0], read
    try:
        yield
    finally:
        _READ[0] = old


def install(J, R, S=None) -> None:
    """J: S5j_system, R: S5r_row_leakage, S: S6a_segmented_rows. Replaces the functions in these modules once."""
    if getattr(J, "_replica_rule", False):
        return
    read_x, leak_states, levels_any = J.read_x, R.leak_states, J.I.levels_any
    CM = J.E4.CellModel
    node_setting = CM.node_setting

    def read_x_replica(cm_r, g_now, theta, kind, idx, node, a_hat, read):
        return read_x(cm_r, g_now, theta, kind, idx, node, factor(cm_r.d_v, node, a_hat, read), read)

    def leak_states_replica(cm_r, g_now, theta, idx, node, a_hat, read, analog):
        with reading(None):                   # the factor below already holds V*
            return leak_states(cm_r, g_now, theta, idx, node, factor(cm_r.d_v, node, a_hat, read), read, analog)

    def levels_any_replica(cm_p, cm_r, n, a, node, read, a_hat=None, sl_step=None, dl_bits=None):
        if node == "supply" and read is not None:
            a_hat = factor(cm_p.d_v, node, a if a_hat is None else a_hat, read)
        with reading(None):
            return levels_any(cm_p, cm_r, n, a, node, read, a_hat, sl_step, dl_bits)

    def node_setting_replica(self, node, a_hat):
        return node_setting(self, node, factor(self.d_v, node, a_hat, _READ[0]))

    J.read_x, R.leak_states, J.I.levels_any, CM.node_setting = (read_x_replica, leak_states_replica, levels_any_replica,
                                                                node_setting_replica)
    row_cases = R.row_cases

    def row_cases_replica(ctx, cm_p, cm_r, unit, top, node, read, *a):
        with reading(read):
            return row_cases(ctx, cm_p, cm_r, unit, top, node, read, *a)
    R.row_cases = row_cases_replica
    if S is not None:
        segment_cases = S.segment_cases

        def segment_cases_replica(ctx, cm_p, cm_r, job, *a):
            with reading(None if job["read"] is None else tuple(job["read"])):
                return segment_cases(ctx, cm_p, cm_r, job, *a)
        S.segment_cases = segment_cases_replica
    J._replica_rule = True
