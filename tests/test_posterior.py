import unittest

import torch

from rfdiffusion.inference.utils import get_mu_xt_x0


class PosteriorTest(unittest.TestCase):
    def check_schedule(self, betas, timestep):
        alphas_bar = torch.cumprod(1 - betas, dim=0)
        xt = torch.full((1, 14, 3), 1.3, dtype=torch.float64, requires_grad=True)
        x0 = torch.full((1, 14, 3), -0.7, dtype=torch.float64, requires_grad=True)
        mu, sigma = get_mu_xt_x0(xt, x0, timestep, betas, alphas_bar)

        prev = alphas_bar[timestep - 2]
        beta = betas[timestep - 1]
        alpha = 1 - beta
        prior_mean = torch.sqrt(prev) * x0[:, 1, :]
        prior_variance = 1 - prev
        observed_variance = alpha * prior_variance + beta
        gain = prior_variance * torch.sqrt(alpha) / observed_variance
        expected = prior_mean + gain * (xt[:, 1, :] - torch.sqrt(alpha) * prior_mean)
        expected_variance = prior_variance * beta / observed_variance
        print(
            f"t={timestep} beta={beta.item():.9f} mean_error={(mu - expected).abs().max().item():.12g}"
        )
        torch.testing.assert_close(sigma, expected_variance, rtol=1e-12, atol=1e-12)
        torch.testing.assert_close(mu, expected, rtol=1e-10, atol=1e-10)
        actual_grad = torch.autograd.grad(mu.sum(), (xt, x0), retain_graph=True)
        expected_grad = torch.autograd.grad(expected.sum(), (xt, x0))
        for actual, reference in zip(actual_grad, expected_grad):
            torch.testing.assert_close(actual, reference, rtol=1e-10, atol=1e-10)

    def test_typical_linear_schedule(self):
        self.check_schedule(torch.linspace(0.04, 0.28, 50, dtype=torch.float64), 25)

    def test_beta_near_one(self):
        self.check_schedule(torch.tensor([0.1, 0.999999], dtype=torch.float64), 2)


if __name__ == "__main__":
    unittest.main(verbosity=2)
