# Tier-specific enrichment report

Enrichment was rerun separately for high-confidence up/down field genes, provisional genes, composition-robust and composition-sensitive subsets, stress-gene-removed genes, locked Task B/Task C panels, and full ranked contrasts. GO Biological Process over-representation results were pruned with semantic similarity (`simplify`, cutoff 0.7). Model-panel analyses are explicitly exploratory because the sets contain only a few genes.

All terms are associations and may reflect tissue composition; they are not evidence of causal or epithelial-intrinsic mechanisms.

## Analysis-set audit

```
                   analysis_set input_symbols mapped_entrez minimum_required
       high_confidence_field_up            71            71               10
     high_confidence_field_down            36            36               10
           provisional_field_up           929           929               10
         provisional_field_down           618           618               10
       composition_robust_field            77            77               10
    composition_sensitive_field            30            30               10
 high_confidence_without_stress           104           104               10
            task_b_locked_panel             5             5                2
            task_c_locked_panel             3             3                2
           qc_excluded_field_up           989           989               10
         qc_excluded_field_down           595           595               10
 executed
     TRUE
     TRUE
     TRUE
     TRUE
     TRUE
     TRUE
     TRUE
     TRUE
     TRUE
     TRUE
     TRUE
```

## Top FDR-significant terms

```
                   analysis_set database
         adjacent_vs_healthy_u1       GO
         adjacent_vs_healthy_u1       GO
         adjacent_vs_healthy_u1       GO
         adjacent_vs_healthy_u1       GO
         adjacent_vs_healthy_u1       GO
       composition_robust_field Reactome
       composition_robust_field Reactome
       composition_robust_field Reactome
       composition_robust_field Reactome
       composition_robust_field Reactome
    composition_sensitive_field Reactome
    composition_sensitive_field Reactome
    composition_sensitive_field Reactome
    composition_sensitive_field Reactome
    composition_sensitive_field Reactome
       high_confidence_field_up Reactome
       high_confidence_field_up Reactome
       high_confidence_field_up Reactome
       high_confidence_field_up Reactome
       high_confidence_field_up Reactome
 high_confidence_without_stress Reactome
 high_confidence_without_stress Reactome
 high_confidence_without_stress Reactome
 high_confidence_without_stress Reactome
 high_confidence_without_stress Reactome
         provisional_field_down       GO
         provisional_field_down       GO
         provisional_field_down       GO
         provisional_field_down       GO
         provisional_field_down       GO
           provisional_field_up       GO
           provisional_field_up       GO
           provisional_field_up Reactome
           provisional_field_up       GO
           provisional_field_up       GO
         qc_excluded_field_down       GO
         qc_excluded_field_down       GO
         qc_excluded_field_down       GO
         qc_excluded_field_down       GO
         qc_excluded_field_down       GO
           qc_excluded_field_up Reactome
           qc_excluded_field_up       GO
           qc_excluded_field_up       GO
           qc_excluded_field_up       GO
           qc_excluded_field_up       GO
            task_c_locked_panel Reactome
            task_c_locked_panel       GO
            task_c_locked_panel       GO
            task_c_locked_panel       GO
            task_c_locked_panel       GO
       tumor_vs_adjacent_paired       GO
       tumor_vs_adjacent_paired       GO
       tumor_vs_adjacent_paired       GO
       tumor_vs_adjacent_paired       GO
       tumor_vs_adjacent_paired       GO
                                                                                                                 Description
                                                                            mitochondrial respiratory chain complex assembly
                                                                                           extracellular matrix organization
                                                                                        extracellular structure organization
                                                                               external encapsulating structure organization
                                                                                                collagen fibril organization
                                                                                                           ECM proteoglycans
                                                                                           Extracellular matrix organization
 Regulation of Insulin-like Growth Factor (IGF) transport and uptake by Insulin-like Growth Factor Binding Proteins (IGFBPs)
                                                                                     Degradation of the extracellular matrix
                                                                                                        Collagen degradation
                                                                                           Extracellular matrix organization
                                                                                                           ECM proteoglycans
                                                                                     Degradation of the extracellular matrix
                                                                                                   CRMPs in Sema3A signaling
                                                                                          Integrin cell surface interactions
                                                                                           Extracellular matrix organization
                                                                                     Degradation of the extracellular matrix
                                                                                                           ECM proteoglycans
 Regulation of Insulin-like Growth Factor (IGF) transport and uptake by Insulin-like Growth Factor Binding Proteins (IGFBPs)
                                                                                                        Collagen degradation
                                                                                           Extracellular matrix organization
                                                                                                           ECM proteoglycans
                                                                                     Degradation of the extracellular matrix
 Regulation of Insulin-like Growth Factor (IGF) transport and uptake by Insulin-like Growth Factor Binding Proteins (IGFBPs)
                                                                                                        Collagen degradation
                                                                                           carboxylic acid catabolic process
                                                                                                  cellular catabolic process
                                                                                            small molecule catabolic process
                                                                                                fatty acid metabolic process
                                                                                                     lipid catabolic process
                                                                                                  regulation of angiogenesis
                                                                                           extracellular matrix organization
                                                                                           Extracellular matrix organization
                                                                                                     cell-substrate adhesion
                                                                   regulation of cellular response to growth factor stimulus
                                                                                           carboxylic acid catabolic process
                                                                                                  cellular catabolic process
                                                                                                fatty acid metabolic process
                                                                                            small molecule catabolic process
                                                                                                     lipid catabolic process
                                                                                           Extracellular matrix organization
                                                                                           extracellular matrix organization
                                                                                       regulation of vasculature development
                                                                                                     cell-substrate adhesion
                                                                   regulation of cellular response to growth factor stimulus
                                                                                                       Hyaluronan metabolism
                                                                                                            skin development
                                                                                                       epidermis development
                                                                                             hyaluronan biosynthetic process
                                                                                                hyaluronan catabolic process
                                                                                        ribonucleoprotein complex biogenesis
                                                                                                         ribosome biogenesis
                                                                                                             rRNA processing
                                                                                                      rRNA metabolic process
                                                                                          ribosomal small subunit biogenesis
 adjusted_p_value
     6.944944e-09
     6.944944e-09
     6.944944e-09
     6.944944e-09
     6.944944e-09
     9.365179e-05
     9.365179e-05
     9.365179e-05
     1.544872e-04
     1.035213e-02
     3.083578e-06
     3.847071e-04
     2.991288e-03
     8.525393e-03
     8.525393e-03
     3.745859e-12
     2.494624e-09
     3.051806e-09
     4.766109e-06
     2.185311e-05
     4.476297e-11
     1.991229e-09
     3.932961e-08
     1.628566e-07
     1.200348e-04
     1.743057e-07
     3.768643e-07
     3.768643e-07
     3.880467e-07
     2.512486e-05
     5.024767e-16
     1.262560e-15
     5.381520e-15
     1.982031e-13
     8.312796e-13
     3.706851e-07
     6.773725e-07
     7.011292e-07
     5.804645e-06
     3.590907e-05
     4.723658e-26
     2.354156e-21
     1.875442e-16
     4.676657e-15
     1.456473e-14
     1.597443e-02
     3.472435e-02
     3.472435e-02
     3.472435e-02
     3.472435e-02
     6.792308e-09
     6.792308e-09
     6.792308e-09
     6.792308e-09
     6.792308e-09
```

