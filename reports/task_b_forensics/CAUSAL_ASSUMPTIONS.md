# Causal assumptions

```mermaid
flowchart LR
  D[Age and anatomical site] --> Y[CRC status]
  D --> C[Cell composition]
  Y --> A[Procurement in the observed cohort]
  Y --> C
  Y --> X[Within-cell transcript changes]
  A --> I[Ischemia and handling response]
  A --> C
  I --> E[Measured bulk expression]
  C --> E
  X --> E
  Q[Platform and batch] --> E
  E --> S[Model score]
```

The Task B diagram in [CONFOUNDING_IDENTIFIABILITY_REPORT](CONFOUNDING_IDENTIFIABILITY_REPORT.md#causal-diagram) adds the recruitment route and the balanced array plates.

This graph is a plausible account of recruitment and assay mechanisms. The disease-to-acquisition link is deterministic in the observed contrast. In another sampling design it need not be. An expression-based composition proxy may capture a biological mediator, a procurement effect or a common effect of both. Conditioning on it can block a genuine pathway or induce bias. Stress markers also respond to several biological and technical processes. Attenuation after projection measures sensitivity to a chosen adjustment. It is not a causal decomposition. Disease-specific direct effects require an explicitly justified design and additional identifying assumptions.
