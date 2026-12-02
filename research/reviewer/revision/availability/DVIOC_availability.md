# DVIOC comparison record

**Reference.** Xiangli Li, Yalin Kou and Yongqi Mi. *A density variation and inverse outliers clustering algorithm for datasets with large density differences*. Neurocomputing 650 (2025), 130866. https://doi.org/10.1016/j.neucom.2025.130866

The publisher's abstract and introduction describe a variation-adjusted local density used to select and merge representative points. A local-outlier-factor rule identifies interior points for neighborhood microclusters. A dynamic fuzzy assignment then labels residual observations. In IDP, removing a certified majority can instead change which neighbors and density evidence are available on the residual set. Both address uneven densities. Relative recovery of rare clusters on identical observations requires predictions from both methods.

**Implementation and numerical evidence.** The inspection on 2 December 2026 found the published abstract, introduction and section excerpts. They did not establish the exact center-merging and fuzzy assignment rules and benchmark settings needed for a checked reproduction. No verifiable author implementation, per-sample predictions or published matched input/metric rows could be identified from the sources below. DVIOC therefore has no numerical result in this comparison. This records what could be verified in this audit and makes no assertion about private or unindexed releases.

| Source queried | Search or direct record | Finding |
| --- | --- | --- |
| Publisher | https://www.sciencedirect.com/science/article/abs/pii/S0925231225015383 | Public preview identifies the methods and broad test families; accessible section excerpts do not identify a numerical matched case or supply a complete specification. |
| Crossref | https://api.crossref.org/works/10.1016/j.neucom.2025.130866 | Publication metadata and publisher text-mining endpoints. The record supplied no linked research object under `relation`. |
| GitHub public repository search | https://api.github.com/search/repositories?q=DVIOC and https://api.github.com/search/repositories?q=DVIOC%20in%3Areadme | No repository hits for either query. The README search for "inverse outliers" returned two unrelated projects. |
| Gitee public repository search | https://gitee.com/api/v5/search/repositories?q=DVIOC | No repository hits. |
| DataCite and Figshare | https://api.datacite.org/dois?query=relatedIdentifiers.relatedIdentifier%3A%2210.1016%2Fj.neucom.2025.130866%22 and https://api.figshare.com/v2/articles?resource_doi=10.1016%2Fj.neucom.2025.130866 | No record linked to the article DOI. DataCite also yielded zero for the acronym or title fragment "density variation and inverse outliers". |
| Zenodo | https://zenodo.org/api/records?q=%22DVIOC%22&size=1 | No record for this acronym. |
| OpenAlex, Unpaywall, Semantic Scholar | https://openalex.org/W4412084655 and https://www.semanticscholar.org/paper/de9ec2cd0c5565bdc363050907d41c9975944fe3 | No public full-text URL in the records examined. |

An author-linked distribution, full specification plus validation fixture, or checked per-observation predictions for the shared inputs would enable the pending same-input comparison.
