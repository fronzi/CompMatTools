#Marco Fronzi
"""Random-forest regression of the bulk modulus K_VRH on the matminer elastic-tensor
dataset (composition, oxidation-state and density features), single train/test split,
with a histogram of the residuals.

    python ElasticTensorML.py [--test-size 0.2] [--seed 1] [--n-estimators 50] [--out rf_regression_residuals]

The dataset is downloaded by matminer on first use (network access needed).
"""

import argparse
import sys
from pathlib import Path

import numpy as np

try:
    from compmattools import style
except ImportError:  # running from a clone without `pip install`, or with an older install
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    for _m in [m for m in sys.modules if m.split(".")[0] == "compmattools"]:
        del sys.modules[_m]
    from compmattools import style

TOOL_ID = "elastic_tensor_ml"


def featurise():
    """Load the elastic tensor dataset and build the feature table."""
    from matminer.featurizers.conversions import StrToComposition, CompositionToOxidComposition
    from matminer.featurizers.composition import ElementProperty, OxidationStates
    from matminer.featurizers.structure import DensityFeatures
    from matminer.datasets.convenience_loaders import load_elastic_tensor

    # Load the elastic tensor dataset
    df = load_elastic_tensor()

    # Drop unnecessary columns
    unwanted_columns = ["volume", "nsites", "elastic_anisotropy", "G_VRH", "poisson_ratio",
                        "compliance_tensor", "elastic_tensor", "elastic_tensor_original",
                        "K_Voigt", "G_Voigt", "K_Reuss", "G_Reuss"]
    df = df.drop(unwanted_columns, axis=1)

    # Create Composition and ElementProperty features
    df = StrToComposition().featurize_dataframe(df, "formula")
    ep_feat = ElementProperty.from_preset(preset_name="magpie")
    df = ep_feat.featurize_dataframe(df, col_id="composition")

    # Add oxidation state features
    df = CompositionToOxidComposition().featurize_dataframe(df, "composition", ignore_errors=True)
    os_feat = OxidationStates()
    df = os_feat.featurize_dataframe(df, "composition_oxid", ignore_errors=True)

    # Add Density features
    df_feat = DensityFeatures()
    df = df_feat.featurize_dataframe(df, "structure")
    return df


def train(df, test_size=0.2, seed=1, n_estimators=50):
    from sklearn.ensemble import RandomForestRegressor
    from sklearn.model_selection import train_test_split
    from sklearn.metrics import mean_squared_error

    # Define target variable (bulk modulus) and input features
    y = df['K_VRH'].values
    excluded_columns = ["K_VRH", "formula", "material_id", "structure", "composition", "composition_oxid"]
    X = df.drop(excluded_columns, axis=1)

    # Split data into training and test sets
    X_train, X_test, y_train, y_test = train_test_split(X, y, test_size=test_size, random_state=seed)

    # Create and train a Random Forest Regressor model
    rf_reg = RandomForestRegressor(n_estimators=n_estimators, random_state=seed)
    rf_reg.fit(X_train, y_train)

    # Evaluate the model on training and test data
    metrics = {
        "train_R2": rf_reg.score(X_train, y_train),
        "train_RMSE_GPa": np.sqrt(mean_squared_error(y_true=y_train, y_pred=rf_reg.predict(X_train))),
        "test_R2": rf_reg.score(X_test, y_test),
        "test_RMSE_GPa": np.sqrt(mean_squared_error(y_true=y_test, y_pred=rf_reg.predict(X_test))),
    }
    residuals = (y_train - rf_reg.predict(X_train), y_test - rf_reg.predict(X_test))
    return rf_reg, metrics, residuals


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--test-size", type=float, default=0.2)
    p.add_argument("--seed", type=int, default=1, help="random_state of the split and the forest (default 1)")
    p.add_argument("--n-estimators", type=int, default=50)
    p.add_argument("--out", default="rf_regression_residuals", help="figure stem (PDF and PNG)")
    style.add_arguments(p)
    a = p.parse_args(argv)

    df = featurise()
    rf_reg, m, (res_train, res_test) = train(df, a.test_size, a.seed, a.n_estimators)

    # Display model evaluation metrics
    print(f'Training R2: {m["train_R2"]:.3f}')
    print(f'Training RMSE: {m["train_RMSE_GPa"]:.3f} GPa')
    print(f'Test R2: {m["test_R2"]:.3f}')
    print(f'Test RMSE: {m["test_RMSE_GPa"]:.3f} GPa')
    if a.no_plot:
        return 0

    # Visualize the residuals
    import matplotlib.pyplot as plt

    caveats = [f"Random forest ({a.n_estimators} trees, seed {a.seed}) on the matminer elastic-tensor dataset, "
               f"single {1 - a.test_size:.0%}/{a.test_size:.0%} split; no cross-validation.",
               f"Train RMSE {m['train_RMSE_GPa']:.2f} GPa, test RMSE {m['test_RMSE_GPa']:.2f} GPa, test R2 {m['test_R2']:.3f}.",
               "Histograms normalised to probability per bin."]
    bins = np.linspace(min(res_train.min(), res_test.min()), max(res_train.max(), res_test.max()), 40)
    for name, stem in style.variants(a.style, a.out):
        with style.use(name):
            fig, ax = style.figure("single", aspect=0.72)
            for r, label, color in ((res_train, "train", style.BLUE), (res_test, "test", style.VERMILLION)):
                ax.hist(r, bins=bins, weights=np.full(len(r), 1 / len(r)), alpha=0.55, label=label, color=color, lw=0)
            ax.axvline(0, color=style.MUTED, lw=0.7, ls=(0, (4, 3)))
            ax.set_xlabel(r"Residual $K_\mathrm{VRH}^\mathrm{true} - K_\mathrm{VRH}^\mathrm{pred}$ (GPa)")
            ax.set_ylabel("Probability per bin")
            ax.legend(title=f"test RMSE {m['test_RMSE_GPa']:.1f} GPa", loc="upper right")
            style.save(fig, stem, TOOL_ID, __file__, argv, [], caveats)
    if a.show:
        plt.show()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
