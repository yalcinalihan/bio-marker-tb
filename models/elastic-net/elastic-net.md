# Elastic Net (glmnet)

Separate Python entry point: `python models/elastic-net/elastic_net.py --output results/native`.

Implementation shares the [native glmnet runner](../glmnet/README.md). The alpha grid is 0.1, 0.25, 0.5, 0.75, 0.9. Matched-panel comparisons remain a separate evaluation step.
