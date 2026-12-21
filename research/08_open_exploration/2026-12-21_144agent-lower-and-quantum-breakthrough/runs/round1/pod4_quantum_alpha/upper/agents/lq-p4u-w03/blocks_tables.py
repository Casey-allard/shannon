"""Thin wrappers around the author's own blocks_proto computations (seat w03)."""
import blocks_proto as bp


def m2_block_sizes(m):
    return bp.m2_block_sizes(m)


def d4_decomp_v0():
    return bp.mults_v0


def d4_decomp_q0():
    return bp.mults_q0


def localizer_blocks(m, mults):
    return bp.localizer_blocks(m, mults)
