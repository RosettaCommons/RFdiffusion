"""Run one unconditional 64-residue design on an Intel Arc Pro B70."""

import argparse
import logging
from contextlib import ExitStack, contextmanager
from pathlib import Path
from unittest.mock import patch

import dgl
import torch
from omegaconf import OmegaConf

with torch.serialization.safe_globals([slice]):
    from rfdiffusion import Track_module
from rfdiffusion.inference.model_runners import Sampler
from scripts import run_inference
from se3_transformer.model import basis
from se3_transformer.model.layers import attention, convolution, norm


LENGTH = 64


class FixedGraph:
    def __init__(self, xyz, include_self):
        if xyz.shape != (1, LENGTH, 3):
            raise ValueError("Expected one 64-residue monomer")
        mask = torch.ones((LENGTH, LENGTH), device=xyz.device, dtype=torch.bool)
        if not include_self:
            mask.fill_diagonal_(False)
        self.src, self.dst = mask.nonzero(as_tuple=True)
        self.incoming = (self.dst * LENGTH + self.src).argsort()
        self.edata = {"rel_pos": (xyz[0, self.dst] - xyz[0, self.src]).detach()}

    def edges(self):
        return self.src, self.dst

    def by_destination(self, values):
        return values[self.incoming].reshape(LENGTH, -1, *values.shape[1:])


def build_graph(xyz, pair, idx, *, top_k):
    if top_k not in (0, LENGTH) or not torch.equal(idx - idx[:, :1], torch.arange(LENGTH, device=idx.device)[None]):
        raise ValueError("Expected the two complete-graph layouts of the fixed unconditional design")
    graph = FixedGraph(xyz, include_self=top_k == LENGTH)
    return graph, pair[0, graph.src, graph.dst].unsqueeze(-1)


@contextmanager
def fixed_layouts(device):
    def dot(graph, keys, queries):
        return (keys * queries[graph.dst]).sum(-1, keepdim=True)

    def normalize(graph, scores):
        incoming = graph.by_destination(scores).softmax(dim=1)
        return incoming.reshape_as(scores)[graph.incoming]

    def accumulate(graph, values):
        return graph.by_destination(values).sum(dim=1)

    with ExitStack() as stack:
        for owner, name, replacement in (
            (Sampler, "inference_device", staticmethod(lambda: device)),
            (Track_module, "make_topk_graph", build_graph), (Track_module, "make_full_graph", build_graph),
            (dgl.ops, "e_dot_v", dot), (attention, "edge_softmax", normalize), (dgl.ops, "copy_e_sum", accumulate),
        ):
            stack.enter_context(patch.object(owner, name, replacement))
        for module in (basis, attention, convolution, norm):
            stack.enter_context(patch.object(module, "nvtx_range", torch.profiler.record_function))
        yield


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New directory for the design")
    args = parser.parse_args()
    if not torch.xpu.is_available():
        parser.error("No Intel XPU available; run on a B70 compute node with XPU-enabled PyTorch")
    device = torch.device("xpu", torch.xpu.current_device())
    if "B70" not in torch.xpu.get_device_name(device).upper():
        parser.error("This entry point has only been validated on the Arc Pro B70")
    config = OmegaConf.load(Path(__file__).resolve().parents[1] / "config/inference/base.yaml")
    config.contigmap.contigs = ["64-64"]
    config.inference.num_designs = 1
    config.inference.deterministic = True
    config.inference.write_trajectory = False
    config.inference.output_prefix = str(args.output.resolve() / "design")
    args.output.mkdir(parents=True, exist_ok=False)
    logging.basicConfig(level=logging.INFO)
    with fixed_layouts(device):
        run_inference.main.__wrapped__(config)
    torch.xpu.synchronize(device)


if __name__ == "__main__":
    main()