"""Bulk modulus versus composition for a materials dataset: histogram, scatter against
element 'fractions', random-forest feature importance, and box plot by space group.

    python VariablesCorrelations.py dataframe.csv [--elements Si C Li O] [--target K_VRH] \
        [--formula-col formula] [--group-col space_group_y] [--outdir .] [--seed 0]

Defaults reproduce the original script. Note the caveat on the element 'fraction' below.
"""

import argparse
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns
from sklearn.model_selection import train_test_split
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import mean_squared_error, r2_score

try:
    from compmattools import style
except ImportError:  # running from a clone without `pip install`, or with an older install
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    for _m in [m for m in sys.modules if m.split(".")[0] == "compmattools"]:
        del sys.modules[_m]
    from compmattools import style

TOOL_ID = "variables_correlations"


def element_fractions(df, elements_to_include, formula_col="formula"):
    """As in the original: occurrences of the symbol in str(list of '-'-separated parts)
    divided by the length of that string. Not a stoichiometric fraction."""
    df = df.copy()
    df['elements'] = df[formula_col].apply(lambda x: str(x).split('-'))
    for element in elements_to_include:
        df[element] = df['elements'].apply(lambda x: str(x).count(element) / len(str(x)))
    return df


def random_forest(df, elements_to_include, target="K_VRH", seed=None):
    X = df[elements_to_include]
    y = df[target]
    X_train, X_test, y_train, y_test = train_test_split(X, y, test_size=0.2, random_state=42)
    rf = RandomForestRegressor(random_state=seed)
    rf.fit(X_train, y_train)
    y_pred = rf.predict(X_test)
    return rf, mean_squared_error(y_test, y_pred), r2_score(y_test, y_pred)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("csv", nargs="?", default="dataframe.csv")
    p.add_argument("--elements", nargs="+", default=['Si', 'C', 'Li', 'O'])
    p.add_argument("--target", default="K_VRH", help="bulk modulus column, GPa (default K_VRH)")
    p.add_argument("--formula-col", default="formula")
    p.add_argument("--group-col", default="space_group_y", help="column for the box plot (default space_group_y)")
    p.add_argument("--outdir", default=".")
    p.add_argument("--seed", type=int, default=None,
                   help="random_state of the forest (default None: not reproducible, as in the original)")
    p.add_argument("--style", choices=list(style.STYLES), default="editorial")
    p.add_argument("--no-plot", action="store_true")
    p.add_argument("--show", action="store_true")
    a = p.parse_args(argv)
    out = Path(a.outdir)
    elements_to_include = a.elements

    # Load the dataset
    df = element_fractions(pd.read_csv(a.csv), elements_to_include, a.formula_col)

    # Machine Learning Modeling (Optional)
    rf, mse, r2 = random_forest(df, elements_to_include, a.target, a.seed)
    print(f"Random forest on the held-out 20%: MSE = {mse:.4g} GPa^2, R2 = {r2:.4f}")

    # Calculate correlation coefficients
    correlation_matrix = df[elements_to_include + [a.target]].corr()
    print(correlation_matrix)
    if a.no_plot:
        return 0
    caveats = ["The element 'fraction' counts substring occurrences in the formula string divided by its length; "
               "it is not a stoichiometric fraction.",
               f"Random forest (seed {a.seed}) on an 80/20 split: test MSE = {mse:.4g} GPa^2, R2 = {r2:.3f}."]
    save = lambda fig, name, dpi: style.save(fig, out / name, TOOL_ID, __file__, argv, [a.csv], caveats, dpi=dpi)
    _ctx = style.use(a.style)
    _ctx.__enter__()

    # Visualize the distribution of bulk modulus
    fig = plt.figure(figsize=(style.WIDTH_IN['single'], 2.8))
    sns.histplot(df[a.target], bins=10, kde=True)
    plt.xlabel('Bulk Modulus (GPa)')
    plt.ylabel('Count')
    save(fig, 'BulkModDist', 600)

    # Explore the relationship between elements and bulk modulus
    fig = plt.figure(figsize=(style.WIDTH_IN['single'], 3.0))
    for element in elements_to_include:
        sns.scatterplot(x=element, y=a.target, data=df, label=element)
    plt.xlabel('Element "fraction" (see caveat; dimensionless)')
    plt.ylabel('Bulk Modulus (GPa)')
    plt.legend(loc='upper center', ncol=4, fontsize='x-small')
    save(fig, 'ConcSpaceGroup', 600)

    # Visualize Feature Importance
    feature_importance_df = pd.DataFrame({'Element': elements_to_include, 'Importance': rf.feature_importances_})
    feature_importance_df.sort_values('Importance', ascending=False, inplace=True)

    fig = plt.figure(figsize=(style.WIDTH_IN['single'], 2.4))
    sns.barplot(x='Importance', y='Element', data=feature_importance_df)
    plt.xlabel('Feature Importance')
    plt.ylabel('Element')
    save(fig, 'ML', 300)

    # Explore the relationship between space group and bulk modulus
    fig = plt.figure(figsize=(style.WIDTH_IN['single'], 2.8))
    sns.boxplot(x=a.group_col, y=a.target, data=df)
    plt.xlabel('Space Group')
    plt.ylabel('Bulk Modulus (GPa)')
    plt.xticks(rotation='vertical')
    save(fig, 'Correlations', 600)
    _ctx.__exit__(None, None, None)
    if a.show:
        plt.show()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
