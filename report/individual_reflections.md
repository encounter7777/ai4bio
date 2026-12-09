# CS290Y Individual Reflections and Disclosures

Each student submits their own reflection, in English and within 300 words. The drafts below use different aspects of the project. The bracketed prompts mark contributions the project records do not identify. Each author should replace their prompt with a specific contribution and revise the takeaway to match their experience.

## Shizhang Fang (2026E8018482015)

I ran the experiments on the HPC cluster and brought back the outputs for analysis. When our first ablation differed from the published result, I requested an implementation check and a 128-dimensional comparison on the same splits. I also requested a matching run on the 1:10 test set. In that comparison, adding structure to the PCA model recovered more positives, yet the false positives lowered F1 at the fixed threshold. I learned to check the source of the negative labels and the decision threshold before drawing conclusions about a feature.

## Mengyi Cao (2026E8018482012)

[Describe one data or label check you actually performed, or replace this topic with your own contribution.] What stood out to me was how we built the negative pool. Reported non-SL pairs and randomly sampled unlabeled pairs both counted as negatives, but the models flagged the two groups at different rates. I would report errors by negative source in a similar study because the overall rate can hide where most errors occur.

## Jingyun Chen (2026E8018482013)

[Describe one implementation, training, or reproducibility check you actually performed, or replace this topic with your own contribution.] The matched folds helped me see what makes an ablation interpretable. Both variants used the same training, validation, and test pairs, and preprocessing parameters came from each training fold. I would keep the splits and checkpoint selection rule fixed before comparing another set of input features.

## Yuanshu Li (2026192915)

[Describe one results, figure, or presentation task you actually completed, or replace this topic with your own contribution.] The fold-by-fold PCA comparison changed how I read the averages. The mean ranking gain from structure was small, and the direction varied across folds. When presenting a similar result, I would show the paired differences alongside the mean to make that variation visible.

## Code and Data Sources

The project reused the `MLP` class in the authors' `Struct2SL.py` at commit `ac6a825e1d8bd297ece53dcdf31f9c00cfb5456f` and their version 2 processed data. The project scripts handle gene-pair construction, fold-specific training and preprocessing, the structure ablation, PCA, and evaluation on the expanded test set. [Upstream code](https://github.com/hyr-hit/Struct2SL/blob/ac6a825e1d8bd297ece53dcdf31f9c00cfb5456f/Struct2SL.py) · [Processed data](https://doi.org/10.6084/m9.figshare.33439123.v2)

## AI Tool Use

OpenAI Codex assisted with implementing and reviewing the experiment scripts, checking metrics against archived predictions, generating figures, and drafting, translating, and editing the report and documentation. Codex also helped draft this reflection worksheet. Each student supplies and verifies the details of their own contribution and experience.
