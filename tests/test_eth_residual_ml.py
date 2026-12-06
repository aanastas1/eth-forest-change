import unittest

import numpy as np

from scripts.eth_residual_ml import assign_folds, block_ids, ols_fit_predict, r2_score, standardize


class ResidualMlTests(unittest.TestCase):
    def test_block_assignment_never_splits_a_block(self) -> None:
        x = np.repeat(np.arange(20, dtype=float) * 200 + 1, 4)
        y = np.tile(np.arange(4, dtype=float) * 2 + 1, 20)
        ids = block_ids(x, y)
        folds = assign_folds(ids)
        for block in np.unique(ids):
            self.assertEqual(np.unique(folds[ids == block]).size, 1)

    def test_ols_recovers_known_coefficients(self) -> None:
        rng = np.random.default_rng(42)
        features = rng.normal(size=(500, 3))
        coefficients = np.array([2.0, -0.5, 1.25])
        target = 3.0 + features @ coefficients
        prediction, standardized_coefficients = ols_fit_predict(features, target, features[:20])
        np.testing.assert_allclose(prediction, target[:20], atol=1e-10)
        np.testing.assert_allclose(standardized_coefficients, coefficients * features.std(axis=0) / target.std(), atol=1e-10)

    def test_noise_target_has_zero_expected_out_of_fold_r2(self) -> None:
        rng = np.random.default_rng(6)
        features = rng.normal(size=(1000, 3))
        target = rng.normal(size=1000)
        folds = np.arange(target.size) % 5
        prediction = np.empty(target.size)
        for fold in range(5):
            train = folds != fold
            test = folds == fold
            prediction[test], _ = ols_fit_predict(features[train], target[train], features[test])
        self.assertLess(abs(r2_score(target, prediction)), 0.05)

    def test_permutation_ranking_prefers_informative_feature(self) -> None:
        rng = np.random.default_rng(7)
        features = rng.normal(size=(1000, 3))
        target = 4.0 * features[:, 1] + rng.normal(scale=0.1, size=features.shape[0])
        train_x, test_x, _, _ = standardize(features[:800], features[800:])
        train_y = target[:800]
        prediction, _ = ols_fit_predict(train_x, train_y, test_x)
        baseline = r2_score(target[800:], prediction)
        drops = []
        for index in range(features.shape[1]):
            shuffled = test_x.copy()
            shuffled[:, index] = rng.permutation(shuffled[:, index])
            permuted_prediction, _ = ols_fit_predict(train_x, train_y, shuffled)
            drops.append(baseline - r2_score(target[800:], permuted_prediction))
        self.assertEqual(int(np.argmax(drops)), 1)


if __name__ == "__main__":
    unittest.main()
