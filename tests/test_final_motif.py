"""Exercise upstream sample_step with deterministic model predictions."""

import logging
import types
import unittest

import torch

from rfdiffusion.inference import model_runners


class FinalMotifTest(unittest.TestCase):
    def make_sampler(self, sampler_class, mask, align=True):
        sampler = object.__new__(sampler_class)
        sampler.device = torch.device("cpu")
        sampler.mask_str = torch.tensor([mask], dtype=torch.bool)
        sampler.diffusion_mask = sampler.mask_str.clone()
        sampler.inf_conf = types.SimpleNamespace(align_motif=align)
        sampler.preprocess_conf = types.SimpleNamespace(motif_sidechain_input=False)
        sampler.diffuser = types.SimpleNamespace(T=2)
        sampler.diffuser_conf = types.SimpleNamespace(partial_T=None)
        sampler.symmetry = None
        sampler.cyclic_reses = torch.zeros(3, dtype=torch.bool)
        sampler.denoiser = object.__new__(model_runners.iu.Denoise)
        sampler.denoiser._log = logging.getLogger("test")
        sampler._preprocess = lambda seq, xt, t: (
            torch.zeros(1, 3),
            None,
            torch.zeros(1, 3, 22),
            None,
            None,
            None,
            torch.zeros(1, 1, 3, 3, 44),
            torch.zeros(1, 1, 3, 27, 3),
            None,
        )
        sampler.model = lambda *a, **k: (
            None,
            None,
            torch.zeros(1, 3, 3, 3),
            None,
            None,
            None,
            None,
        )
        return sampler

    def setUp(self):
        self.xt = torch.zeros(3, 14, 3)
        self.xt[0, :3] = torch.tensor([[0.0, 0, 0], [1, 0, 0], [1, 1, 0]])
        self.xt[1, :3] = torch.tensor([[2.0, 1, 0], [3, 1, 0], [3, 2, 0]])
        self.xt[2, :3] = torch.tensor([[4.0, 2, 0], [5, 2, 0], [5, 3, 1]])
        self.prediction = self.xt.clone() + torch.tensor([7.0, -2, 3])
        self.prediction[2, 0, 0] += 0.75

    def sample(self, sampler):
        sampler.allatom = lambda *a: (None, self.prediction.unsqueeze(0).clone())
        return sampler.sample_step(
            t=2, x_t=self.xt, seq_init=torch.zeros(3, 22), final_step=2
        )[1]

    def test_final_step_restores_fixed_backbone(self):
        for cls in (model_runners.Sampler, model_runners.SelfConditioning):
            with self.subTest(sampler=cls.__name__):
                sampler = self.make_sampler(cls, [True, False, True])
                expected = sampler.denoiser.align_to_xt_motif(
                    self.prediction.clone(), self.xt, sampler.mask_str.reshape(-1)
                )
                result = self.sample(sampler)
                motif = result[[0, 2], :3].reshape(-1, 3)
                reference = self.xt[[0, 2], :3].reshape(-1, 3)
                torch.testing.assert_close(
                    torch.cdist(motif, motif), torch.cdist(reference, reference)
                )
                torch.testing.assert_close(result[[0, 2], :3], self.xt[[0, 2], :3])
                torch.testing.assert_close(result[1, :3], expected[1, :3])

    def test_no_motif_leaves_prediction_unchanged(self):
        for cls in (model_runners.Sampler, model_runners.SelfConditioning):
            with self.subTest(sampler=cls.__name__):
                result = self.sample(self.make_sampler(cls, [False, False, False]))
                torch.testing.assert_close(result, self.prediction)

    def test_alignment_disabled_preserves_generated_coordinates(self):
        for cls in (model_runners.Sampler, model_runners.SelfConditioning):
            with self.subTest(sampler=cls.__name__):
                sampler = self.make_sampler(cls, [True, False, True], align=False)
                result = self.sample(sampler)
                torch.testing.assert_close(result[[0, 2], :3], self.xt[[0, 2], :3])
                torch.testing.assert_close(result[1], self.prediction[1])


if __name__ == "__main__":
    unittest.main(verbosity=2)
