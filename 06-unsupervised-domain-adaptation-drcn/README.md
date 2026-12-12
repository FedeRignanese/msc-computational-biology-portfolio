# Unsupervised domain adaptation with Deep Reconstruction-Classification Networks

*Course: Deep Learning — MSc QCB, University of Trento (A.Y. 2021/22).*

PyTorch implementation of **DRCN** (Ghifary *et al.*, ECCV 2016) on the **Adaptiope** benchmark (20 classes, *product images* ↔ *real life*).
The encoder is shared between a supervised classification branch (source labels) and an unsupervised reconstruction branch (target images).

## Implementation (`drcn_unsupervised_domain_adaptation.ipynb`)
- Data pipeline with resize/crop, Gaussian and impulse-noise augmentation.
- Two encoders: original DRCN CNN and ImageNet-pretrained **AlexNet** (first 4 conv layers frozen) with matching decoder.
- Xavier initialisation, Adam, checkpointing/resume, TensorBoard logging; trained on GPU (Google Colab).
- Experiments: learning-rate sweep, source-only vs UDA in both directions, effect of the reconstruction weight λ.

## Key results (AlexNet encoder, lr 1e-4, λ = 0.8, target accuracy %)
| Setting | Real→Product | Product→Real |
|---|---|---|
| Source only | 63.00 | 46.00 |
| DRCN (UDA) | **69.75** | **50.25** |

The original small DRCN CNN gained < 1 point, motivating the pretrained encoder.
