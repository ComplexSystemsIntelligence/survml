> Fit mixtures with several numbers of clusters and compare AIC and BIC. Returns (table, best_model); criterion ("aic" or "bic") picks the model.

Source: https://complexsystemsintelligence.github.io/survml/api/generated/survml.mixture.select_n_components.html

# survml.mixture.select_n_components

survml.mixture.select_n_components(*time*, *event=None*, *Xc=None*, *Xd=None*, *n_components=range(1,7)*, *criterion='aic'*, ***kwargs*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/mixture.html#select_n_components)

Fit mixtures with several numbers of clusters and compare AIC and BIC.

Returns `(table,best_model)`; `criterion` (`"aic"` or `"bic"`) picks the model.
