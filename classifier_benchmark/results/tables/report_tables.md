### Genus: population accuracy and accuracy when called, % (mean over 3 panels, min–max)

| method | include pop. acc. | include acc. when called | exclude_0.995 pop. acc. | exclude_0.995 acc. when called | exclude_0.987 pop. acc. | exclude_0.987 acc. when called |
|---|---|---|---|---|---|---|
| prFBA consensus (exact-tie, shipped) | 89.4 (86.1–93.9) | 96.4 (95.2–97.9) | 43.2 (35.5–51.7) | 75.2 (72.6–76.7) | 35.1 (26.9–45.3) | 70.4 (67.8–72.1) |
| prFBA anchor (exact-tie) | 85.9 (82.9–90.2) | 89.5 (86.6–93.6) | 41.7 (34.1–50.0) | 70.3 (68.8–71.1) | 33.9 (25.9–43.8) | 66.2 (64.3–67.3) |
| prFBA consensus (legacy tree) | 88.3 (86.5–90.9) | 96.4 (95.8–96.7) | 44.7 (36.6–54.0) | 77.3 (73.9–79.2) | 36.9 (28.1–48.0) | 72.2 (69.1–73.9) |
| prFBA anchor (legacy tree) | 92.2 (91.8–92.6) | 95.4 (94.6–95.8) | 45.0 (36.9–54.0) | 73.7 (71.5–74.9) | 36.5 (27.9–47.2) | 68.9 (66.5–70.3) |
| RDP naive Bayes, conf 0.8 | 79.5 (75.2–84.8) | 93.0 (91.3–94.9) | 56.5 (52.3–58.9) | 87.5 (84.5–89.2) | 48.6 (45.6–50.3) | 87.5 (83.3–90.0) |
| RDP naive Bayes, conf 0.5 | 84.7 (81.3–89.1) | 90.6 (88.5–93.2) | 64.0 (59.5–66.4) | 80.1 (77.0–81.8) | 57.4 (54.0–59.1) | 78.2 (74.1–81.0) |
| QIIME 2 sklearn NB, conf 0.7 | 68.8 (63.2–76.4) | 83.3 (78.5–89.4) | 49.7 (47.0–51.2) | 72.8 (72.2–73.5) | 44.4 (41.6–46.0) | 68.8 (68.4–69.2) |
| QIIME 2 sklearn NB, region-trained, conf 0.7 | 82.4 (78.1–89.1) | 95.4 (94.2–96.8) | 61.9 (57.7–64.3) | 86.2 (82.1–88.7) | 56.8 (52.3–60.0) | 84.5 (79.9–87.2) |
| SINTAX, cutoff 0.8 | 66.0 (59.4–74.4) | 92.4 (90.6–94.5) | 32.8 (31.1–33.8) | 89.5 (86.9–91.4) | 28.5 (27.8–29.5) | 89.3 (86.9–90.6) |
| SINTAX, cutoff 0.5 | 79.1 (75.2–83.7) | 88.4 (85.7–91.6) | 52.0 (49.1–53.9) | 82.1 (79.0–84.5) | 49.6 (44.7–52.5) | 81.3 (77.7–83.6) |
| QIIME 2 VSEARCH consensus (0.51) | 70.6 (55.5–79.0) | 92.9 (89.5–95.5) | 54.5 (43.8–60.5) | 81.8 (78.5–83.5) | 49.6 (39.1–55.5) | 78.2 (74.0–80.5) |
| VSEARCH top hit | 89.4 (87.8–91.1) | 93.2 (91.5–95.1) | 58.7 (53.9–61.2) | 69.5 (69.2–70.0) | 54.4 (49.2–57.1) | 64.9 (64.0–65.6) |
|   same, N-run references dropped | 70.7 (55.7–79.1) | 92.8 (89.4–95.5) | 54.5 (43.8–60.6) | 81.9 (78.5–83.6) | 49.7 (39.1–55.7) | 78.2 (74.0–80.5) |
|   top hit, N-run references dropped | 89.3 (87.7–91.0) | 93.2 (91.5–95.1) | 58.8 (54.0–61.2) | 69.6 (69.2–70.1) | 54.5 (49.3–57.2) | 65.0 (64.2–65.7) |
| IDTAXA, threshold 60 | 66.3 (58.2–78.6) | 98.9 (98.5–99.3) | not run | not run | not run | not run |
| IDTAXA, threshold 50 | 72.5 (65.5–83.4) | 98.3 (97.9–98.6) | not run | not run | not run | not run |
| Kraken 2 (confidence 0) | 50.7 (39.1–67.8) | 99.8 (99.7–100.0) | not run | not run | not run | not run |
| Emu, panel as one sample (FL only) | 18.9 (2.0–31.4) | 69.9 (44.4–84.4) | not run | not run | not run | not run |
| Emu, one-read samples (FL only) | 95.5 (93.7–98.5) | 99.3 (98.8–99.9) | not run | not run | not run | not run |

### Species: population accuracy and accuracy when called, % (mean over 3 panels, min–max)

| method | include pop. acc. | include acc. when called | exclude_0.995 pop. acc. | exclude_0.995 acc. when called | exclude_0.987 pop. acc. | exclude_0.987 acc. when called |
|---|---|---|---|---|---|---|
| prFBA consensus (exact-tie, shipped) | 58.6 (53.0–66.4) | 97.8 (96.7–100.0) | 1.1 (0.4–1.6) | 2.3 (0.7–3.2) | 0.6 (0.2–1.0) | 1.4 (0.4–2.1) |
| prFBA anchor (exact-tie) | 70.6 (65.8–77.6) | 71.4 (66.7–78.0) | 1.6 (0.6–2.4) | 2.2 (0.6–3.1) | 0.8 (0.3–1.2) | 1.2 (0.3–1.8) |
| prFBA consensus (legacy tree) | 53.4 (47.2–61.5) | 89.7 (89.1–90.1) | 0.9 (0.3–1.3) | 2.6 (0.8–3.5) | 0.5 (0.2–0.8) | 1.7 (0.4–2.4) |
| prFBA anchor (legacy tree) | 74.9 (71.7–77.0) | 75.8 (72.7–77.8) | 1.6 (0.6–2.3) | 2.2 (0.6–3.0) | 0.8 (0.3–1.2) | 1.2 (0.3–1.7) |
| RDP naive Bayes, conf 0.8 | 36.8 (25.4–53.0) | 60.4 (49.4–76.1) | 0.9 (0.4–1.4) | 3.3 (1.0–4.7) | 0.6 (0.2–0.9) | 2.6 (0.6–3.7) |
| RDP naive Bayes, conf 0.5 | 43.5 (31.4–60.7) | 52.0 (40.0–69.1) | 1.2 (0.5–1.7) | 2.1 (0.7–2.9) | 0.8 (0.2–1.1) | 1.6 (0.4–2.2) |
| QIIME 2 sklearn NB, conf 0.7 | 25.9 (14.8–43.5) | 45.1 (30.8–67.0) | 0.8 (0.3–1.1) | 1.8 (0.8–2.5) | 0.5 (0.2–0.7) | 1.3 (0.4–1.8) |
| QIIME 2 sklearn NB, region-trained, conf 0.7 | 38.5 (24.7–60.3) | 71.4 (61.2–89.6) | 1.6 (0.5–2.2) | 4.7 (1.2–7.2) | 1.5 (0.3–2.4) | 4.5 (0.7–7.6) |
| SINTAX, cutoff 0.8 | 47.5 (42.7–52.9) | 77.8 (77.3–78.1) | 1.1 (0.3–1.5) | 6.7 (1.2–10.8) | 0.7 (0.1–1.0) | 5.4 (0.8–8.6) |
| SINTAX, cutoff 0.5 | 61.1 (57.7–64.5) | 70.5 (69.4–71.4) | 2.3 (0.5–3.5) | 5.6 (0.9–9.1) | 1.9 (0.3–3.0) | 5.1 (0.6–8.5) |
| QIIME 2 VSEARCH consensus (0.51) | 28.6 (7.0–40.1) | 67.8 (36.8–85.0) | 2.0 (0.1–3.1) | 8.3 (0.6–12.7) | 0.9 (0.1–1.4) | 4.0 (0.3–6.3) |
| VSEARCH top hit | 75.4 (72.9–76.9) | 76.1 (73.8–77.4) | 4.1 (0.6–6.3) | 4.2 (0.6–6.4) | 2.3 (0.3–3.3) | 2.3 (0.3–3.3) |
|   same, N-run references dropped | 28.7 (7.2–40.4) | 67.7 (36.8–84.8) | 2.0 (0.1–3.1) | 8.3 (0.6–12.7) | 0.9 (0.1–1.4) | 4.0 (0.3–6.3) |
|   top hit, N-run references dropped | 75.2 (72.8–76.7) | 76.0 (73.7–77.2) | 4.1 (0.6–6.3) | 4.2 (0.6–6.4) | 2.2 (0.3–3.3) | 2.3 (0.3–3.3) |
| IDTAXA, threshold 60 | 40.7 (32.6–51.9) | 98.5 (97.7–99.9) | not run | not run | not run | not run |
| IDTAXA, threshold 50 | 46.7 (37.9–58.9) | 95.9 (95.2–96.9) | not run | not run | not run | not run |
| Kraken 2 (confidence 0) | 43.2 (36.5–53.0) | 98.6 (97.9–100.0) | not run | not run | not run | not run |
| Emu, panel as one sample (FL only) | 22.0 (0.2–34.9) | 49.3 (2.0–73.3) | not run | not run | not run | not run |
| Emu, one-read samples (FL only) | 93.4 (90.5–98.4) | 95.8 (93.4–99.8) | not run | not run | not run | not run |

### Family: population accuracy and accuracy when called, % (mean over 3 panels, min–max)

| method | include pop. acc. | include acc. when called | exclude_0.995 pop. acc. | exclude_0.995 acc. when called | exclude_0.987 pop. acc. | exclude_0.987 acc. when called |
|---|---|---|---|---|---|---|
| prFBA consensus (exact-tie, shipped) | 94.0 (92.6–95.9) | 98.1 (97.5–98.7) | 53.0 (42.9–65.7) | 84.9 (84.5–85.4) | 46.0 (34.7–61.0) | 83.1 (82.6–83.9) |
| prFBA anchor (exact-tie) | 89.3 (86.9–92.9) | 92.5 (90.5–95.3) | 51.2 (41.1–63.7) | 80.9 (80.6–81.0) | 44.5 (33.4–59.2) | 79.8 (79.3–80.3) |
| prFBA consensus (legacy tree) | 95.7 (95.3–96.0) | 97.1 (96.7–97.5) | 57.6 (46.4–71.5) | 84.5 (84.0–85.1) | 50.3 (37.7–67.1) | 82.7 (82.2–83.5) |
| prFBA anchor (legacy tree) | 94.5 (94.1–94.9) | 97.2 (96.8–97.6) | 55.8 (44.9–69.3) | 85.0 (84.5–85.5) | 48.5 (36.3–64.7) | 83.4 (82.9–84.1) |
| RDP naive Bayes, conf 0.8 | 91.0 (90.4–91.9) | 96.0 (95.5–96.6) | 78.8 (74.0–82.2) | 93.7 (92.6–94.4) | 74.9 (71.0–77.6) | 93.7 (92.7–94.3) |
| RDP naive Bayes, conf 0.5 | 92.8 (92.2–93.7) | 95.2 (94.7–95.8) | 83.6 (79.5–86.5) | 91.4 (89.6–92.4) | 81.8 (77.8–84.5) | 90.9 (89.2–92.0) |
| QIIME 2 sklearn NB, conf 0.7 | 79.6 (75.8–84.9) | 89.3 (86.4–93.4) | 67.5 (64.8–69.4) | 84.5 (84.2–84.7) | 64.7 (61.3–67.1) | 83.8 (83.2–84.2) |
| QIIME 2 sklearn NB, region-trained, conf 0.7 | 91.4 (90.0–93.7) | 96.1 (95.4–97.2) | 81.5 (76.7–84.9) | 92.6 (91.0–93.5) | 78.9 (74.6–82.0) | 92.3 (90.7–93.2) |
| SINTAX, cutoff 0.8 | 73.3 (67.7–80.1) | 94.0 (92.6–95.5) | 46.3 (44.2–47.6) | 92.9 (91.6–93.9) | 43.7 (42.6–44.8) | 93.0 (92.1–93.4) |
| SINTAX, cutoff 0.5 | 84.3 (81.5–87.7) | 91.0 (89.1–93.1) | 68.0 (65.8–69.2) | 87.8 (86.4–89.1) | 68.5 (64.3–71.2) | 88.1 (86.5–89.4) |
| QIIME 2 VSEARCH consensus (0.51) | 81.1 (73.4–85.3) | 95.7 (94.4–97.0) | 74.5 (67.7–78.8) | 93.2 (91.1–94.3) | 73.5 (66.2–78.0) | 92.3 (90.3–93.4) |
| VSEARCH top hit | 92.2 (91.0–93.5) | 95.4 (94.5–96.4) | 71.0 (68.3–72.7) | 81.9 (81.2–82.4) | 70.2 (66.5–72.7) | 81.1 (79.8–82.1) |
|   same, N-run references dropped | 81.1 (73.5–85.3) | 95.7 (94.4–96.9) | 74.5 (67.7–78.8) | 93.2 (91.1–94.3) | 73.5 (66.2–78.0) | 92.3 (90.3–93.4) |
|   top hit, N-run references dropped | 92.2 (90.9–93.5) | 95.3 (94.4–96.4) | 71.1 (68.4–72.7) | 82.0 (81.3–82.4) | 70.3 (66.6–72.7) | 81.2 (79.9–82.2) |
| IDTAXA, threshold 60 | 78.6 (73.4–86.2) | 99.2 (98.8–99.4) | not run | not run | not run | not run |
| IDTAXA, threshold 50 | 82.9 (78.6–89.3) | 98.8 (98.4–99.0) | not run | not run | not run | not run |
| Kraken 2 (confidence 0) | 57.6 (46.3–73.8) | 99.9 (99.8–100.0) | not run | not run | not run | not run |
| Emu, panel as one sample (FL only) | 20.7 (3.4–33.0) | 75.1 (55.5–86.6) | not run | not run | not run | not run |
| Emu, one-read samples (FL only) | 96.0 (94.5–98.4) | 99.5 (99.1–99.9) | not run | not run | not run | not run |

### Genus: outcome shares, % of keys with a defined truth (mean over panels)

| mode | method | correct | misclassified (truth present) | overclassified (truth absent) | no call, truth present | no call, truth absent |
|---|---|---|---|---|---|---|
| include | prFBA consensus (exact-tie, shipped) | 89.4 | 3.3 | 0.0 | 7.2 | 0.0 |
| include | prFBA anchor (exact-tie) | 85.9 | 10.0 | 0.0 | 4.1 | 0.0 |
| include | prFBA consensus (legacy tree) | 88.3 | 3.3 | 0.0 | 8.4 | 0.0 |
| include | prFBA anchor (legacy tree) | 92.2 | 4.5 | 0.0 | 3.3 | 0.0 |
| include | RDP naive Bayes, conf 0.8 | 79.5 | 5.9 | 0.0 | 14.6 | 0.0 |
| include | RDP naive Bayes, conf 0.5 | 84.7 | 8.7 | 0.0 | 6.5 | 0.0 |
| include | QIIME 2 sklearn NB, conf 0.7 | 68.8 | 13.7 | 0.0 | 17.5 | 0.0 |
| include | QIIME 2 sklearn NB, region-trained, conf 0.7 | 82.4 | 4.0 | 0.0 | 13.7 | 0.0 |
| include | SINTAX, cutoff 0.8 | 66.0 | 5.3 | 0.0 | 28.7 | 0.0 |
| include | SINTAX, cutoff 0.5 | 79.1 | 10.4 | 0.0 | 10.6 | 0.0 |
| include | QIIME 2 VSEARCH consensus (0.51) | 70.6 | 5.2 | 0.0 | 24.2 | 0.0 |
| include | VSEARCH top hit | 89.4 | 6.5 | 0.0 | 4.1 | 0.0 |
| include |   same, N-run references dropped | 70.7 | 5.2 | 0.0 | 24.1 | 0.0 |
| include |   top hit, N-run references dropped | 89.3 | 6.5 | 0.0 | 4.1 | 0.0 |
| include | IDTAXA, threshold 60 | 66.3 | 0.7 | 0.0 | 32.9 | 0.0 |
| include | IDTAXA, threshold 50 | 72.5 | 1.3 | 0.0 | 26.2 | 0.0 |
| include | Kraken 2 (confidence 0) | 50.7 | 0.1 | 0.0 | 49.2 | 0.0 |
| include | Emu, panel as one sample (FL only) | 18.9 | 4.6 | 0.0 | 76.5 | 0.0 |
| include | Emu, one-read samples (FL only) | 95.5 | 0.6 | 0.0 | 3.9 | 0.0 |
| exclude_0.995 | prFBA consensus (exact-tie, shipped) | 43.2 | 12.0 | 2.4 | 39.9 | 2.5 |
| exclude_0.995 | prFBA anchor (exact-tie) | 41.7 | 15.3 | 2.5 | 38.1 | 2.5 |
| exclude_0.995 | prFBA consensus (legacy tree) | 44.7 | 11.0 | 2.5 | 39.4 | 2.4 |
| exclude_0.995 | prFBA anchor (legacy tree) | 45.0 | 13.6 | 2.6 | 36.4 | 2.3 |
| exclude_0.995 | RDP naive Bayes, conf 0.8 | 56.5 | 6.9 | 1.1 | 31.6 | 3.9 |
| exclude_0.995 | RDP naive Bayes, conf 0.5 | 64.0 | 13.8 | 2.0 | 17.2 | 2.9 |
| exclude_0.995 | QIIME 2 sklearn NB, conf 0.7 | 49.7 | 17.0 | 1.6 | 28.4 | 3.3 |
| exclude_0.995 | QIIME 2 sklearn NB, region-trained, conf 0.7 | 61.9 | 8.3 | 1.5 | 24.9 | 3.4 |
| exclude_0.995 | SINTAX, cutoff 0.8 | 32.8 | 3.4 | 0.4 | 58.8 | 4.5 |
| exclude_0.995 | SINTAX, cutoff 0.5 | 52.0 | 10.2 | 1.2 | 32.9 | 3.8 |
| exclude_0.995 | QIIME 2 VSEARCH consensus (0.51) | 54.5 | 10.7 | 1.3 | 29.9 | 3.7 |
| exclude_0.995 | VSEARCH top hit | 58.7 | 23.2 | 2.6 | 13.2 | 2.4 |
| exclude_0.995 |   same, N-run references dropped | 54.5 | 10.6 | 1.3 | 30.0 | 3.7 |
| exclude_0.995 |   top hit, N-run references dropped | 58.8 | 23.1 | 2.6 | 13.2 | 2.4 |
| exclude_0.987 | prFBA consensus (exact-tie, shipped) | 35.1 | 12.4 | 2.7 | 47.1 | 2.8 |
| exclude_0.987 | prFBA anchor (exact-tie) | 33.9 | 14.8 | 2.7 | 45.8 | 2.7 |
| exclude_0.987 | prFBA consensus (legacy tree) | 36.9 | 11.8 | 2.8 | 45.8 | 2.6 |
| exclude_0.987 | prFBA anchor (legacy tree) | 36.5 | 13.9 | 2.9 | 44.2 | 2.5 |
| exclude_0.987 | RDP naive Bayes, conf 0.8 | 48.6 | 5.9 | 1.0 | 40.1 | 4.4 |
| exclude_0.987 | RDP naive Bayes, conf 0.5 | 57.4 | 13.8 | 2.2 | 23.4 | 3.2 |
| exclude_0.987 | QIIME 2 sklearn NB, conf 0.7 | 44.4 | 18.4 | 1.7 | 31.8 | 3.7 |
| exclude_0.987 | QIIME 2 sklearn NB, region-trained, conf 0.7 | 56.8 | 8.8 | 1.6 | 28.9 | 3.8 |
| exclude_0.987 | SINTAX, cutoff 0.8 | 28.5 | 3.0 | 0.4 | 63.1 | 5.1 |
| exclude_0.987 | SINTAX, cutoff 0.5 | 49.6 | 10.2 | 1.2 | 34.8 | 4.3 |
| exclude_0.987 | QIIME 2 VSEARCH consensus (0.51) | 49.6 | 12.2 | 1.4 | 32.8 | 4.1 |
| exclude_0.987 | VSEARCH top hit | 54.4 | 26.5 | 2.9 | 13.6 | 2.5 |
| exclude_0.987 |   same, N-run references dropped | 49.7 | 12.2 | 1.4 | 32.7 | 4.1 |
| exclude_0.987 |   top hit, N-run references dropped | 54.5 | 26.4 | 2.9 | 13.6 | 2.5 |

### Species: outcome shares, % of keys with a defined truth (mean over panels)

| mode | method | correct | misclassified (truth present) | overclassified (truth absent) | no call, truth present | no call, truth absent |
|---|---|---|---|---|---|---|
| include | prFBA consensus (exact-tie, shipped) | 58.6 | 0.8 | 0.4 | 39.0 | 1.1 |
| include | prFBA anchor (exact-tie) | 70.6 | 27.0 | 1.4 | 0.9 | 0.2 |
| include | prFBA consensus (legacy tree) | 53.4 | 5.7 | 0.5 | 39.4 | 1.1 |
| include | prFBA anchor (legacy tree) | 74.9 | 22.5 | 1.4 | 1.1 | 0.2 |
| include | RDP naive Bayes, conf 0.8 | 36.8 | 22.0 | 0.7 | 39.6 | 0.8 |
| include | RDP naive Bayes, conf 0.5 | 43.5 | 38.0 | 1.1 | 17.0 | 0.4 |
| include | QIIME 2 sklearn NB, conf 0.7 | 25.9 | 28.4 | 0.7 | 44.1 | 0.9 |
| include | QIIME 2 sklearn NB, region-trained, conf 0.7 | 38.5 | 13.0 | 0.4 | 46.9 | 1.1 |
| include | SINTAX, cutoff 0.8 | 47.5 | 13.0 | 0.6 | 38.0 | 1.0 |
| include | SINTAX, cutoff 0.5 | 61.1 | 24.5 | 1.0 | 12.9 | 0.5 |
| include | QIIME 2 VSEARCH consensus (0.51) | 28.6 | 9.1 | 0.2 | 60.8 | 1.3 |
| include | VSEARCH top hit | 75.4 | 22.3 | 1.4 | 0.8 | 0.2 |
| include |   same, N-run references dropped | 28.7 | 9.2 | 0.2 | 60.5 | 1.3 |
| include |   top hit, N-run references dropped | 75.2 | 22.4 | 1.4 | 0.8 | 0.2 |
| include | IDTAXA, threshold 60 | 40.7 | 0.4 | 0.2 | 57.4 | 1.4 |
| include | IDTAXA, threshold 50 | 46.7 | 1.7 | 0.3 | 50.1 | 1.3 |
| include | Kraken 2 (confidence 0) | 43.2 | 0.3 | 0.2 | 55.0 | 1.3 |
| include | Emu, panel as one sample (FL only) | 22.0 | 10.2 | 0.4 | 66.2 | 1.2 |
| include | Emu, one-read samples (FL only) | 93.4 | 2.8 | 1.3 | 2.5 | 0.1 |
| exclude_0.995 | prFBA consensus (exact-tie, shipped) | 1.1 | 3.0 | 47.0 | 16.7 | 32.2 |
| exclude_0.995 | prFBA anchor (exact-tie) | 1.6 | 6.0 | 70.4 | 13.2 | 8.8 |
| exclude_0.995 | prFBA consensus (legacy tree) | 0.9 | 2.1 | 35.0 | 17.8 | 44.2 |
| exclude_0.995 | prFBA anchor (legacy tree) | 1.6 | 6.0 | 70.5 | 13.2 | 8.7 |
| exclude_0.995 | RDP naive Bayes, conf 0.8 | 0.9 | 3.7 | 24.6 | 16.1 | 54.6 |
| exclude_0.995 | RDP naive Bayes, conf 0.5 | 1.2 | 9.8 | 48.6 | 9.8 | 30.6 |
| exclude_0.995 | QIIME 2 sklearn NB, conf 0.7 | 0.8 | 7.6 | 34.0 | 12.5 | 45.2 |
| exclude_0.995 | QIIME 2 sklearn NB, region-trained, conf 0.7 | 1.6 | 3.0 | 32.9 | 16.1 | 46.3 |
| exclude_0.995 | SINTAX, cutoff 0.8 | 1.1 | 1.2 | 15.8 | 18.5 | 63.4 |
| exclude_0.995 | SINTAX, cutoff 0.5 | 2.3 | 4.4 | 38.6 | 14.1 | 40.6 |
| exclude_0.995 | QIIME 2 VSEARCH consensus (0.51) | 2.0 | 4.9 | 15.6 | 13.9 | 63.6 |
| exclude_0.995 | VSEARCH top hit | 4.1 | 16.3 | 77.6 | 0.4 | 1.6 |
| exclude_0.995 |   same, N-run references dropped | 2.0 | 4.9 | 15.7 | 13.9 | 63.5 |
| exclude_0.995 |   top hit, N-run references dropped | 4.1 | 16.3 | 77.6 | 0.4 | 1.6 |
| exclude_0.987 | prFBA consensus (exact-tie, shipped) | 0.6 | 2.6 | 45.5 | 17.1 | 34.2 |
| exclude_0.987 | prFBA anchor (exact-tie) | 0.8 | 4.4 | 66.7 | 15.1 | 12.9 |
| exclude_0.987 | prFBA consensus (legacy tree) | 0.5 | 1.6 | 31.9 | 18.2 | 47.8 |
| exclude_0.987 | prFBA anchor (legacy tree) | 0.8 | 4.4 | 66.8 | 15.1 | 12.9 |
| exclude_0.987 | RDP naive Bayes, conf 0.8 | 0.6 | 2.3 | 20.6 | 17.5 | 59.0 |
| exclude_0.987 | RDP naive Bayes, conf 0.5 | 0.8 | 7.2 | 44.0 | 12.3 | 35.7 |
| exclude_0.987 | QIIME 2 sklearn NB, conf 0.7 | 0.5 | 7.6 | 32.3 | 12.2 | 47.4 |
| exclude_0.987 | QIIME 2 sklearn NB, region-trained, conf 0.7 | 1.5 | 3.5 | 31.4 | 15.3 | 48.2 |
| exclude_0.987 | SINTAX, cutoff 0.8 | 0.7 | 1.0 | 12.4 | 18.7 | 67.3 |
| exclude_0.987 | SINTAX, cutoff 0.5 | 1.9 | 4.4 | 34.0 | 14.0 | 45.7 |
| exclude_0.987 | QIIME 2 VSEARCH consensus (0.51) | 0.9 | 5.2 | 14.9 | 14.3 | 64.8 |
| exclude_0.987 | VSEARCH top hit | 2.3 | 17.7 | 78.2 | 0.3 | 1.5 |
| exclude_0.987 |   same, N-run references dropped | 0.9 | 5.3 | 15.0 | 14.1 | 64.7 |
| exclude_0.987 |   top hit, N-run references dropped | 2.2 | 17.8 | 78.1 | 0.3 | 1.5 |

### Population accuracy by rank, % — include

| method | Phylum | Class | Order | Family | Genus | Species |
|---|---|---|---|---|---|---|
| prFBA consensus (exact-tie, shipped) | 96.2 | 95.6 | 94.8 | 94.0 | 89.4 | 58.6 |
| prFBA anchor (exact-tie) | 93.7 | 92.1 | 90.4 | 89.3 | 85.9 | 70.6 |
| prFBA consensus (legacy tree) | 95.7 | 95.7 | 95.5 | 95.7 | 88.3 | 53.4 |
| prFBA anchor (legacy tree) | 96.4 | 95.6 | 95.0 | 94.5 | 92.2 | 74.9 |
| RDP naive Bayes, conf 0.8 | 94.5 | 92.6 | 92.2 | 91.0 | 79.5 | 36.8 |
| RDP naive Bayes, conf 0.5 | 95.2 | 93.7 | 93.4 | 92.8 | 84.7 | 43.5 |
| QIIME 2 sklearn NB, conf 0.7 | 87.8 | 85.1 | 82.1 | 79.6 | 68.8 | 25.9 |
| QIIME 2 sklearn NB, region-trained, conf 0.7 | 94.7 | 92.9 | 92.5 | 91.4 | 82.4 | 38.5 |
| SINTAX, cutoff 0.8 | 85.2 | 81.3 | 76.4 | 73.3 | 66.0 | 47.5 |
| SINTAX, cutoff 0.5 | 91.4 | 89.4 | 86.4 | 84.3 | 79.1 | 61.1 |
| QIIME 2 VSEARCH consensus (0.51) | 90.7 | 88.0 | 84.2 | 81.1 | 70.6 | 28.6 |
| VSEARCH top hit | 95.4 | 94.5 | 93.1 | 92.2 | 89.4 | 75.4 |
|   same, N-run references dropped | 90.9 | 88.1 | 84.3 | 81.1 | 70.7 | 28.7 |
|   top hit, N-run references dropped | 95.4 | 94.5 | 93.1 | 92.2 | 89.3 | 75.2 |
| IDTAXA, threshold 60 | 89.2 | 86.0 | 82.3 | 78.6 | 66.3 | 40.7 |
| IDTAXA, threshold 50 | 91.1 | 88.5 | 85.6 | 82.9 | 72.5 | 46.7 |
| Kraken 2 (confidence 0) | 71.9 | 66.3 | 61.4 | 57.6 | 50.7 | 43.2 |
| Emu, panel as one sample (FL only) | 28.7 | 26.0 | 21.6 | 20.7 | 18.9 | 22.0 |
| Emu, one-read samples (FL only) | 96.9 | 96.6 | 96.2 | 96.0 | 95.5 | 93.4 |

### Population accuracy by rank, % — exclude_0.995

| method | Phylum | Class | Order | Family | Genus | Species |
|---|---|---|---|---|---|---|
| prFBA consensus (exact-tie, shipped) | 64.9 | 59.5 | 56.1 | 53.0 | 43.2 | 1.1 |
| prFBA anchor (exact-tie) | 64.3 | 58.2 | 54.5 | 51.2 | 41.7 | 1.6 |
| prFBA consensus (legacy tree) | 66.6 | 62.7 | 60.2 | 57.6 | 44.7 | 0.9 |
| prFBA anchor (legacy tree) | 66.4 | 61.5 | 58.7 | 55.8 | 45.0 | 1.6 |
| RDP naive Bayes, conf 0.8 | 90.2 | 86.8 | 84.1 | 78.8 | 56.5 | 0.9 |
| RDP naive Bayes, conf 0.5 | 91.8 | 88.9 | 87.0 | 83.6 | 64.0 | 1.2 |
| QIIME 2 sklearn NB, conf 0.7 | 81.1 | 77.5 | 72.6 | 67.5 | 49.7 | 0.8 |
| QIIME 2 sklearn NB, region-trained, conf 0.7 | 90.1 | 87.2 | 84.9 | 81.5 | 61.9 | 1.6 |
| SINTAX, cutoff 0.8 | 67.0 | 58.1 | 51.3 | 46.3 | 32.8 | 1.1 |
| SINTAX, cutoff 0.5 | 82.5 | 76.8 | 72.1 | 68.0 | 52.0 | 2.3 |
| QIIME 2 VSEARCH consensus (0.51) | 87.8 | 82.6 | 78.7 | 74.5 | 54.5 | 2.0 |
| VSEARCH top hit | 81.3 | 76.7 | 73.8 | 71.0 | 58.7 | 4.1 |
|   same, N-run references dropped | 87.8 | 82.5 | 78.7 | 74.5 | 54.5 | 2.0 |
|   top hit, N-run references dropped | 81.3 | 76.6 | 73.8 | 71.1 | 58.8 | 4.1 |
| IDTAXA, threshold 60 | – | – | – | – | – | – |
| IDTAXA, threshold 50 | – | – | – | – | – | – |
| Kraken 2 (confidence 0) | – | – | – | – | – | – |
| Emu, panel as one sample (FL only) | – | – | – | – | – | – |
| Emu, one-read samples (FL only) | – | – | – | – | – | – |

### Population accuracy by rank, % — exclude_0.987

| method | Phylum | Class | Order | Family | Genus | Species |
|---|---|---|---|---|---|---|
| prFBA consensus (exact-tie, shipped) | 59.5 | 53.5 | 49.6 | 46.0 | 35.1 | 0.6 |
| prFBA anchor (exact-tie) | 59.0 | 52.3 | 48.3 | 44.5 | 33.9 | 0.8 |
| prFBA consensus (legacy tree) | 61.3 | 56.8 | 53.7 | 50.3 | 36.9 | 0.5 |
| prFBA anchor (legacy tree) | 60.8 | 55.4 | 52.0 | 48.5 | 36.5 | 0.8 |
| RDP naive Bayes, conf 0.8 | 89.7 | 86.1 | 82.7 | 74.9 | 48.6 | 0.6 |
| RDP naive Bayes, conf 0.5 | 91.7 | 88.6 | 86.4 | 81.8 | 57.4 | 0.8 |
| QIIME 2 sklearn NB, conf 0.7 | 80.3 | 76.7 | 71.2 | 64.7 | 44.4 | 0.5 |
| QIIME 2 sklearn NB, region-trained, conf 0.7 | 89.8 | 86.7 | 83.9 | 78.9 | 56.8 | 1.5 |
| SINTAX, cutoff 0.8 | 66.4 | 56.9 | 50.4 | 43.7 | 28.5 | 0.7 |
| SINTAX, cutoff 0.5 | 83.4 | 77.8 | 73.4 | 68.5 | 49.6 | 1.9 |
| QIIME 2 VSEARCH consensus (0.51) | 88.2 | 82.8 | 78.9 | 73.5 | 49.6 | 0.9 |
| VSEARCH top hit | 81.5 | 76.5 | 73.5 | 70.2 | 54.4 | 2.3 |
|   same, N-run references dropped | 88.2 | 82.8 | 78.9 | 73.5 | 49.7 | 0.9 |
|   top hit, N-run references dropped | 81.5 | 76.4 | 73.5 | 70.3 | 54.5 | 2.2 |
| IDTAXA, threshold 60 | – | – | – | – | – | – |
| IDTAXA, threshold 50 | – | – | – | – | – | – |
| Kraken 2 (confidence 0) | – | – | – | – | – | – |
| Emu, panel as one sample (FL only) | – | – | – | – | – | – |
| Emu, one-read samples (FL only) | – | – | – | – | – | – |

### Common support: keys whose prFBA masked record keeps at least one hit, population accuracy %

| method | exclude_0.995 Genus | exclude_0.995 Species | exclude_0.987 Genus | exclude_0.987 Species |
|---|---|---|---|---|
| prFBA consensus (exact-tie, shipped) | 60.0 | 1.4 | 55.1 | 0.9 |
| prFBA anchor (exact-tie) | 57.9 | 2.1 | 53.2 | 1.1 |
| prFBA consensus (legacy tree) | 62.0 | 1.2 | 57.9 | 0.8 |
| prFBA anchor (legacy tree) | 62.5 | 2.1 | 57.3 | 1.1 |
| RDP naive Bayes, conf 0.8 | 56.8 | 0.9 | 49.9 | 0.6 |
| RDP naive Bayes, conf 0.5 | 64.4 | 1.2 | 58.4 | 0.7 |
| QIIME 2 sklearn NB, conf 0.7 | 50.5 | 0.8 | 44.3 | 0.5 |
| QIIME 2 sklearn NB, region-trained, conf 0.7 | 61.8 | 1.3 | 55.6 | 0.7 |
| SINTAX, cutoff 0.8 | 36.2 | 0.8 | 31.1 | 0.5 |
| SINTAX, cutoff 0.5 | 53.5 | 1.4 | 48.7 | 0.9 |
| QIIME 2 VSEARCH consensus (0.51) | 52.2 | 0.9 | 46.1 | 0.5 |
| VSEARCH top hit | 58.3 | 2.1 | 53.3 | 1.1 |
|   same, N-run references dropped | 52.2 | 0.9 | 46.1 | 0.5 |
|   top hit, N-run references dropped | 58.4 | 2.1 | 53.4 | 1.1 |
| IDTAXA, threshold 60 | – | – | – | – |
| IDTAXA, threshold 50 | – | – | – | – |
| Kraken 2 (confidence 0) | – | – | – | – |
| Emu, panel as one sample (FL only) | – | – | – | – |
| Emu, one-read samples (FL only) | – | – | – | – |

### Novelty awareness, all keys: correct call or no call where the masked reference lacks the true taxon (TP + TN), and over-classification (a call where the true taxon is absent), % mean over panels

| method | exclude_0.995 Genus: correct + correct no-call | exclude_0.995 Genus: over-classified | exclude_0.995 Species: correct + correct no-call | exclude_0.995 Species: over-classified | exclude_0.987 Genus: correct + correct no-call | exclude_0.987 Genus: over-classified | exclude_0.987 Species: correct + correct no-call | exclude_0.987 Species: over-classified |
|---|---|---|---|---|---|---|---|---|
| prFBA consensus (exact-tie, shipped) | 45.7 | 2.4 | 33.3 | 47.0 | 37.8 | 2.7 | 34.8 | 45.5 |
| prFBA anchor (exact-tie) | 44.1 | 2.5 | 10.4 | 70.4 | 36.6 | 2.7 | 13.7 | 66.7 |
| prFBA consensus (legacy tree) | 47.1 | 2.5 | 45.1 | 35.0 | 39.5 | 2.8 | 48.3 | 31.9 |
| prFBA anchor (legacy tree) | 47.3 | 2.6 | 10.3 | 70.5 | 39.0 | 2.9 | 13.7 | 66.8 |
| RDP naive Bayes, conf 0.8 | 60.4 | 1.1 | 55.5 | 24.6 | 53.0 | 1.0 | 59.6 | 20.6 |
| RDP naive Bayes, conf 0.5 | 66.9 | 2.0 | 31.8 | 48.6 | 60.6 | 2.2 | 36.4 | 44.0 |
| QIIME 2 sklearn NB, conf 0.7 | 53.1 | 1.6 | 45.9 | 34.0 | 48.0 | 1.7 | 47.9 | 32.3 |
| QIIME 2 sklearn NB, region-trained, conf 0.7 | 65.3 | 1.5 | 47.9 | 32.9 | 60.7 | 1.6 | 49.8 | 31.4 |
| SINTAX, cutoff 0.8 | 37.3 | 0.4 | 64.4 | 15.8 | 33.5 | 0.4 | 68.0 | 12.4 |
| SINTAX, cutoff 0.5 | 55.8 | 1.2 | 42.9 | 38.6 | 53.9 | 1.2 | 47.6 | 34.0 |
| QIIME 2 VSEARCH consensus (0.51) | 58.2 | 1.3 | 65.6 | 15.6 | 53.7 | 1.4 | 65.7 | 14.9 |
| VSEARCH top hit | 61.1 | 2.6 | 5.7 | 77.6 | 57.0 | 2.9 | 3.8 | 78.2 |
|   same, N-run references dropped | 58.2 | 1.3 | 65.5 | 15.7 | 53.8 | 1.4 | 65.6 | 15.0 |
|   top hit, N-run references dropped | 61.2 | 2.6 | 5.7 | 77.6 | 57.0 | 2.9 | 3.8 | 78.1 |
| IDTAXA, threshold 60 | – | – | – | – | – | – | – | – |
| IDTAXA, threshold 50 | – | – | – | – | – | – | – | – |
| Kraken 2 (confidence 0) | – | – | – | – | – | – | – | – |
| Emu, panel as one sample (FL only) | – | – | – | – | – | – | – | – |
| Emu, one-read samples (FL only) | – | – | – | – | – | – | – | – |

### Sensitivity: keys with no exclusion-search canary miss (every prFBA record hit at >= tau also found by vsearch), population accuracy %

| method | exclude_0.995 Genus | exclude_0.995 Species | exclude_0.987 Genus | exclude_0.987 Species |
|---|---|---|---|---|
| prFBA consensus (exact-tie, shipped) | 43.1 | 1.1 | 33.8 | 0.6 |
| prFBA anchor (exact-tie) | 41.6 | 1.6 | 32.7 | 0.7 |
| prFBA consensus (legacy tree) | 44.6 | 0.9 | 35.7 | 0.5 |
| prFBA anchor (legacy tree) | 44.9 | 1.6 | 35.3 | 0.7 |
| RDP naive Bayes, conf 0.8 | 56.5 | 0.9 | 48.0 | 0.6 |
| RDP naive Bayes, conf 0.5 | 64.0 | 1.2 | 56.8 | 0.8 |
| QIIME 2 sklearn NB, conf 0.7 | 49.7 | 0.8 | 43.9 | 0.5 |
| QIIME 2 sklearn NB, region-trained, conf 0.7 | 61.9 | 1.6 | 56.4 | 1.6 |
| SINTAX, cutoff 0.8 | 32.8 | 1.1 | 28.0 | 0.7 |
| SINTAX, cutoff 0.5 | 52.0 | 2.3 | 49.2 | 1.9 |
| QIIME 2 VSEARCH consensus (0.51) | 54.5 | 2.0 | 49.1 | 0.9 |
| VSEARCH top hit | 58.7 | 4.1 | 54.1 | 2.3 |
|   same, N-run references dropped | 54.5 | 2.0 | 49.2 | 0.9 |
|   top hit, N-run references dropped | 58.8 | 4.1 | 54.2 | 2.3 |
| IDTAXA, threshold 60 | – | – | – | – |
| IDTAXA, threshold 50 | – | – | – | – |
| Kraken 2 (confidence 0) | – | – | – | – |
| Emu, panel as one sample (FL only) | – | – | – | – |
| Emu, one-read samples (FL only) | – | – | – | – |

### Genus population accuracy by region, % — include

| method | FullLength16S | V1-V2 | V1-V3 | V3-V4 | V4 | V4-V5 | V4-V5_944R | V7-V9 |
|---|---|---|---|---|---|---|---|---|
| prFBA consensus (exact-tie, shipped) | 97.4 | 90.1 | 92.5 | 88.1 | 84.4 | 87.9 | 88.2 | 88.1 |
| prFBA anchor (exact-tie) | 97.5 | 88.0 | 91.1 | 84.2 | 78.1 | 82.8 | 83.5 | 84.0 |
| prFBA consensus (legacy tree) | 94.1 | 89.4 | 92.0 | 88.8 | 84.1 | 86.2 | 86.4 | 86.8 |
| prFBA anchor (legacy tree) | 96.7 | 92.9 | 94.5 | 92.1 | 88.6 | 90.8 | 91.0 | 92.0 |
| RDP naive Bayes, conf 0.8 | 87.5 | 84.8 | 86.2 | 79.0 | 72.9 | 76.6 | 76.3 | 74.9 |
| RDP naive Bayes, conf 0.5 | 89.2 | 88.7 | 88.9 | 85.8 | 80.0 | 83.2 | 82.9 | 80.5 |
| QIIME 2 sklearn NB, conf 0.7 | 87.4 | 67.1 | 79.6 | 68.8 | 58.1 | 64.3 | 66.8 | 61.2 |
| QIIME 2 sklearn NB, region-trained, conf 0.7 | 87.4 | 85.6 | 87.9 | 82.3 | 72.8 | 82.6 | 80.7 | 81.0 |
| SINTAX, cutoff 0.8 | 85.5 | 75.4 | 78.5 | 57.1 | 51.9 | 58.2 | 61.1 | 64.1 |
| SINTAX, cutoff 0.5 | 93.6 | 86.3 | 88.5 | 72.8 | 69.0 | 71.1 | 76.0 | 78.2 |
| QIIME 2 VSEARCH consensus (0.51) | 76.5 | 72.4 | 74.0 | 70.8 | 62.2 | 69.4 | 71.0 | 69.6 |
| VSEARCH top hit | 97.6 | 90.6 | 94.0 | 89.0 | 79.8 | 87.8 | 89.1 | 89.0 |
|   same, N-run references dropped | 76.5 | 72.5 | 74.2 | 70.9 | 62.2 | 69.4 | 71.0 | 69.7 |
|   top hit, N-run references dropped | 97.4 | 90.6 | 94.0 | 89.0 | 79.8 | 87.6 | 88.9 | 88.9 |
| IDTAXA, threshold 60 | 87.1 | 69.3 | 75.0 | 63.1 | 53.9 | 61.8 | 60.6 | 63.2 |
| IDTAXA, threshold 50 | 91.6 | 75.0 | 80.6 | 69.0 | 61.0 | 67.5 | 69.1 | 69.5 |
| Kraken 2 (confidence 0) | 76.1 | 58.1 | 63.9 | 47.4 | 37.3 | 42.0 | 42.0 | 43.8 |
| Emu, panel as one sample (FL only) | 18.9 | – | – | – | – | – | – | – |
| Emu, one-read samples (FL only) | 95.5 | – | – | – | – | – | – | – |

### Genus population accuracy by region, % — exclude_0.987

| method | FullLength16S | V1-V2 | V1-V3 | V3-V4 | V4 | V4-V5 | V4-V5_944R | V7-V9 |
|---|---|---|---|---|---|---|---|---|
| prFBA consensus (exact-tie, shipped) | 44.9 | 42.7 | 43.9 | 32.2 | 28.0 | 29.5 | 30.4 | 31.6 |
| prFBA anchor (exact-tie) | 44.9 | 41.5 | 43.0 | 31.2 | 26.2 | 28.0 | 29.0 | 30.2 |
| prFBA consensus (legacy tree) | 47.5 | 44.4 | 46.1 | 34.7 | 29.4 | 31.2 | 31.8 | 33.1 |
| prFBA anchor (legacy tree) | 46.8 | 44.1 | 45.9 | 34.4 | 28.5 | 30.8 | 31.4 | 33.0 |
| RDP naive Bayes, conf 0.8 | 63.7 | 54.8 | 59.4 | 49.3 | 36.6 | 42.2 | 42.2 | 44.1 |
| RDP naive Bayes, conf 0.5 | 68.6 | 63.1 | 66.8 | 57.2 | 48.6 | 51.7 | 53.0 | 52.8 |
| QIIME 2 sklearn NB, conf 0.7 | 67.9 | 47.8 | 56.6 | 42.2 | 30.2 | 39.3 | 39.9 | 34.9 |
| QIIME 2 sklearn NB, region-trained, conf 0.7 | 67.9 | 60.8 | 65.4 | 55.2 | 48.1 | 52.6 | 55.3 | 52.1 |
| SINTAX, cutoff 0.8 | 44.8 | 37.0 | 38.9 | 22.6 | 17.6 | 21.4 | 23.6 | 25.7 |
| SINTAX, cutoff 0.5 | 64.3 | 57.1 | 58.8 | 44.3 | 39.4 | 43.8 | 45.1 | 47.3 |
| QIIME 2 VSEARCH consensus (0.51) | 60.8 | 54.8 | 58.3 | 50.6 | 41.9 | 42.4 | 46.5 | 44.3 |
| VSEARCH top hit | 63.5 | 58.8 | 62.4 | 49.7 | 52.8 | 47.5 | 54.0 | 48.8 |
|   same, N-run references dropped | 61.2 | 54.8 | 58.5 | 50.6 | 41.9 | 42.4 | 46.5 | 44.4 |
|   top hit, N-run references dropped | 63.7 | 59.1 | 62.7 | 49.7 | 52.8 | 47.4 | 54.0 | 48.8 |
| IDTAXA, threshold 60 | – | – | – | – | – | – | – | – |
| IDTAXA, threshold 50 | – | – | – | – | – | – | – | – |
| Kraken 2 (confidence 0) | – | – | – | – | – | – | – | – |
| Emu, panel as one sample (FL only) | – | – | – | – | – | – | – | – |
| Emu, one-read samples (FL only) | – | – | – | – | – | – | – | – |

### Paired difference from prFBA consensus (exact-tie) in population accuracy, percentage points [95% CI, bootstrap over source genomes], per panel (original / kmeans / random); common support = keys whose prFBA masked record keeps at least one hit

| method | mode | rank | all keys | common support |
|---|---|---|---|---|
| prFBA anchor (exact-tie) | include | Genus | -3.7 [-4.2, -3.2] / -3.7 [-4.2, -3.2] / -3.3 [-3.8, -2.7] | = all keys |
| prFBA anchor (exact-tie) | include | Species | +11.2 [+10.7, +11.7] / +12.1 [+11.6, +12.5] / +12.8 [+12.4, +13.3] | = all keys |
| prFBA anchor (exact-tie) | exclude_0.995 | Genus | -1.8 [-2.0, -1.5] / -1.3 [-1.5, -1.0] / -1.5 [-1.7, -1.2] | -1.9 [-2.2, -1.6] / -1.9 [-2.2, -1.5] / -2.6 [-3.0, -2.2] |
| prFBA anchor (exact-tie) | exclude_0.995 | Species | +0.1 [+0.1, +0.2] / +0.8 [+0.7, +0.8] / +0.6 [+0.5, +0.7] | +0.1 [+0.1, +0.2] / +1.0 [+0.9, +1.1] / +0.9 [+0.8, +1.0] |
| prFBA anchor (exact-tie) | exclude_0.987 | Genus | -1.5 [-1.7, -1.2] / -1.1 [-1.3, -0.9] / -1.0 [-1.2, -0.8] | -1.6 [-1.9, -1.4] / -1.8 [-2.2, -1.5] / -2.2 [-2.6, -1.8] |
| prFBA anchor (exact-tie) | exclude_0.987 | Species | +0.1 [+0.0, +0.1] / +0.2 [+0.2, +0.3] / +0.1 [+0.1, +0.2] | +0.1 [+0.0, +0.1] / +0.3 [+0.3, +0.4] / +0.2 [+0.2, +0.3] |
| prFBA consensus (legacy tree) | include | Genus | -3.0 [-3.4, -2.6] / -0.7 [-1.2, -0.2] / +0.3 [-0.2, +0.9] | = all keys |
| prFBA consensus (legacy tree) | include | Species | -4.9 [-5.4, -4.4] / -4.9 [-5.4, -4.4] / -5.9 [-6.4, -5.3] | = all keys |
| prFBA consensus (legacy tree) | exclude_0.995 | Genus | +2.2 [+1.9, +2.6] / +1.2 [+0.9, +1.5] / +1.1 [+0.8, +1.3] | +2.4 [+2.0, +2.7] / +1.7 [+1.3, +2.2] / +1.9 [+1.5, +2.3] |
| prFBA consensus (legacy tree) | exclude_0.995 | Species | -0.1 [-0.1, -0.0] / -0.3 [-0.3, -0.2] / -0.2 [-0.3, -0.1] | -0.1 [-0.1, -0.0] / -0.3 [-0.4, -0.3] / -0.3 [-0.4, -0.2] |
| prFBA consensus (legacy tree) | exclude_0.987 | Genus | +2.7 [+2.4, +3.0] / +1.6 [+1.4, +1.9] / +1.2 [+1.0, +1.4] | +3.0 [+2.7, +3.3] / +2.8 [+2.3, +3.2] / +2.6 [+2.2, +3.1] |
| prFBA consensus (legacy tree) | exclude_0.987 | Species | -0.0 [-0.1, -0.0] / -0.2 [-0.2, -0.1] / -0.1 [-0.2, -0.1] | -0.0 [-0.1, -0.0] / -0.2 [-0.3, -0.2] / -0.2 [-0.3, -0.1] |
| prFBA anchor (legacy tree) | include | Genus | -1.7 [-2.1, -1.2] / +4.3 [+3.8, +4.8] / +5.6 [+5.2, +6.2] | = all keys |
| prFBA anchor (legacy tree) | include | Species | +10.6 [+10.1, +11.1] / +19.5 [+18.9, +20.1] / +18.7 [+18.1, +19.3] | = all keys |
| prFBA anchor (legacy tree) | exclude_0.995 | Genus | +2.2 [+1.9, +2.5] / +1.9 [+1.6, +2.1] / +1.4 [+1.2, +1.6] | +2.4 [+2.0, +2.7] / +2.7 [+2.4, +3.1] / +2.5 [+2.1, +2.9] |
| prFBA anchor (legacy tree) | exclude_0.995 | Species | +0.1 [+0.1, +0.2] / +0.7 [+0.6, +0.8] / +0.6 [+0.6, +0.7] | +0.2 [+0.1, +0.2] / +0.9 [+0.8, +1.0] / +0.9 [+0.8, +1.0] |
| prFBA anchor (legacy tree) | exclude_0.987 | Genus | +1.9 [+1.6, +2.2] / +1.4 [+1.2, +1.6] / +1.0 [+0.8, +1.2] | +2.1 [+1.8, +2.5] / +2.4 [+2.0, +2.8] / +2.1 [+1.7, +2.5] |
| prFBA anchor (legacy tree) | exclude_0.987 | Species | +0.1 [+0.0, +0.1] / +0.2 [+0.2, +0.3] / +0.2 [+0.1, +0.2] | +0.1 [+0.0, +0.1] / +0.3 [+0.2, +0.4] / +0.3 [+0.2, +0.4] |
| RDP naive Bayes, conf 0.8 | include | Genus | -9.1 [-9.7, -8.5] / -9.8 [-10.6, -9.1] / -10.9 [-11.7, -10.2] | = all keys |
| RDP naive Bayes, conf 0.8 | include | Species | -13.5 [-14.2, -12.7] / -24.3 [-25.2, -23.4] / -27.6 [-28.4, -26.8] | = all keys |
| RDP naive Bayes, conf 0.8 | exclude_0.995 | Genus | +0.6 [-0.1, +1.3] / +16.0 [+15.2, +17.0] / +23.3 [+22.4, +24.3] | -2.8 [-3.4, -2.2] / -2.8 [-3.6, -2.1] / -3.8 [-4.6, -3.0] |
| RDP naive Bayes, conf 0.8 | exclude_0.995 | Species | -0.1 [-0.1, -0.0] / -0.2 [-0.4, -0.1] / -0.1 [-0.3, +0.0] | -0.1 [-0.2, -0.0] / -0.7 [-0.9, -0.6] / -0.7 [-0.8, -0.5] |
| RDP naive Bayes, conf 0.8 | exclude_0.987 | Genus | +0.3 [-0.3, +1.0] / +16.8 [+15.9, +17.7] / +23.4 [+22.5, +24.3] | -4.8 [-5.4, -4.2] / -4.9 [-5.7, -4.1] / -5.9 [-6.7, -5.2] |
| RDP naive Bayes, conf 0.8 | exclude_0.987 | Species | -0.1 [-0.1, -0.0] / -0.1 [-0.2, -0.0] / +0.0 [-0.1, +0.1] | -0.1 [-0.1, -0.0] / -0.5 [-0.7, -0.4] / -0.5 [-0.6, -0.4] |
| RDP naive Bayes, conf 0.5 | include | Genus | -4.9 [-5.4, -4.3] / -4.5 [-5.1, -3.8] / -4.8 [-5.5, -4.2] | = all keys |
| RDP naive Bayes, conf 0.5 | include | Species | -5.7 [-6.5, -5.0] / -18.1 [-18.9, -17.1] / -21.6 [-22.4, -20.8] | = all keys |
| RDP naive Bayes, conf 0.5 | exclude_0.995 | Genus | +7.7 [+7.1, +8.4] / +23.8 [+23.0, +24.6] / +30.9 [+30.0, +31.8] | +4.2 [+3.6, +4.8] / +4.9 [+4.2, +5.6] / +4.2 [+3.5, +4.9] |
| RDP naive Bayes, conf 0.5 | exclude_0.995 | Species | +0.0 [-0.0, +0.1] / +0.1 [-0.0, +0.3] / +0.2 [+0.1, +0.4] | +0.0 [-0.1, +0.1] / -0.4 [-0.5, -0.2] / -0.3 [-0.4, -0.1] |
| RDP naive Bayes, conf 0.5 | exclude_0.987 | Genus | +8.8 [+8.1, +9.4] / +25.9 [+25.0, +26.8] / +32.3 [+31.4, +33.1] | +3.2 [+2.7, +3.8] / +3.8 [+3.1, +4.6] / +2.9 [+2.2, +3.6] |
| RDP naive Bayes, conf 0.5 | exclude_0.987 | Species | +0.0 [-0.0, +0.1] / +0.2 [+0.0, +0.3] / +0.3 [+0.1, +0.4] | +0.0 [-0.1, +0.1] / -0.3 [-0.4, -0.2] / -0.3 [-0.4, -0.1] |
| QIIME 2 sklearn NB, conf 0.7 | include | Genus | -17.5 [-18.2, -16.9] / -21.4 [-22.2, -20.6] / -22.9 [-23.6, -22.2] | = all keys |
| QIIME 2 sklearn NB, conf 0.7 | include | Species | -23.0 [-23.7, -22.2] / -36.8 [-37.6, -36.1] / -38.2 [-38.9, -37.6] | = all keys |
| QIIME 2 sklearn NB, conf 0.7 | exclude_0.995 | Genus | -4.8 [-5.4, -4.0] / +8.8 [+8.0, +9.7] / +15.6 [+14.7, +16.5] | -7.6 [-8.3, -6.9] / -9.8 [-10.6, -9.0] / -11.1 [-11.9, -10.2] |
| QIIME 2 sklearn NB, conf 0.7 | exclude_0.995 | Species | -0.1 [-0.2, -0.0] / -0.5 [-0.7, -0.4] / -0.4 [-0.5, -0.2] | -0.1 [-0.2, -0.0] / -1.0 [-1.2, -0.8] / -0.9 [-1.1, -0.8] |
| QIIME 2 sklearn NB, conf 0.7 | exclude_0.987 | Genus | -3.7 [-4.4, -3.0] / +12.5 [+11.6, +13.3] / +19.1 [+18.2, +20.0] | -8.7 [-9.4, -8.1] / -11.1 [-11.9, -10.3] / -12.4 [-13.2, -11.6] |
| QIIME 2 sklearn NB, conf 0.7 | exclude_0.987 | Species | -0.1 [-0.1, -0.0] / -0.3 [-0.4, -0.2] / -0.1 [-0.2, +0.1] | -0.1 [-0.1, -0.0] / -0.7 [-0.9, -0.6] / -0.6 [-0.7, -0.5] |
| QIIME 2 sklearn NB, region-trained, conf 0.7 | include | Genus | -4.8 [-5.3, -4.3] / -8.4 [-9.1, -7.8] / -8.0 [-8.7, -7.4] | = all keys |
| QIIME 2 sklearn NB, region-trained, conf 0.7 | include | Species | -6.2 [-6.8, -5.5] / -25.8 [-26.6, -25.0] / -28.4 [-29.1, -27.7] | = all keys |
| QIIME 2 sklearn NB, region-trained, conf 0.7 | exclude_0.995 | Genus | +6.0 [+5.4, +6.6] / +21.3 [+20.4, +22.1] / +28.8 [+27.9, +29.7] | +2.8 [+2.2, +3.3] / +1.8 [+1.1, +2.5] / +1.0 [+0.3, +1.7] |
| QIIME 2 sklearn NB, region-trained, conf 0.7 | exclude_0.995 | Species | +0.1 [+0.0, +0.2] / +0.5 [+0.3, +0.7] / +1.0 [+0.8, +1.2] | +0.1 [+0.0, +0.2] / -0.4 [-0.6, -0.2] / -0.2 [-0.4, -0.1] |
| QIIME 2 sklearn NB, region-trained, conf 0.7 | exclude_0.987 | Genus | +7.0 [+6.4, +7.7] / +25.2 [+24.3, +26.1] / +33.1 [+32.2, +34.0] | +1.6 [+1.1, +2.1] / +0.4 [-0.3, +1.1] / -0.4 [-1.1, +0.2] |
| QIIME 2 sklearn NB, region-trained, conf 0.7 | exclude_0.987 | Species | +0.1 [+0.0, +0.1] / +0.9 [+0.8, +1.1] / +1.7 [+1.5, +1.9] | +0.1 [+0.0, +0.1] / -0.4 [-0.5, -0.2] / -0.2 [-0.4, -0.1] |
| SINTAX, cutoff 0.8 | include | Genus | -19.6 [-20.2, -18.9] / -24.1 [-24.8, -23.5] / -26.7 [-27.4, -26.0] | = all keys |
| SINTAX, cutoff 0.8 | include | Species | -13.6 [-14.1, -13.0] / -9.5 [-10.1, -9.0] / -10.4 [-10.9, -9.8] | = all keys |
| SINTAX, cutoff 0.8 | exclude_0.995 | Genus | -18.1 [-18.7, -17.5] / -8.5 [-9.3, -7.7] / -4.5 [-5.2, -3.7] | -20.6 [-21.2, -20.0] / -24.2 [-25.0, -23.5] / -26.3 [-27.1, -25.5] |
| SINTAX, cutoff 0.8 | exclude_0.995 | Species | -0.2 [-0.2, -0.1] / -0.2 [-0.3, -0.0] / +0.3 [+0.1, +0.4] | -0.2 [-0.2, -0.1] / -0.9 [-1.1, -0.8] / -0.8 [-0.9, -0.7] |
| SINTAX, cutoff 0.8 | exclude_0.987 | Genus | -17.1 [-17.7, -16.4] / -3.6 [-4.4, -2.7] / +0.9 [+0.1, +1.7] | -21.5 [-22.2, -20.9] / -24.3 [-25.1, -23.5] / -26.2 [-27.0, -25.3] |
| SINTAX, cutoff 0.8 | exclude_0.987 | Species | -0.1 [-0.1, -0.0] / -0.0 [-0.1, +0.1] / +0.2 [+0.1, +0.4] | -0.1 [-0.2, -0.1] / -0.6 [-0.8, -0.5] / -0.5 [-0.6, -0.4] |
| SINTAX, cutoff 0.5 | include | Genus | -10.2 [-10.7, -9.7] / -10.0 [-10.6, -9.4] / -10.9 [-11.5, -10.4] | = all keys |
| SINTAX, cutoff 0.5 | include | Species | -1.9 [-2.4, -1.4] / +4.7 [+4.2, +5.2] / +4.7 [+4.2, +5.1] | = all keys |
| SINTAX, cutoff 0.5 | exclude_0.995 | Genus | -2.6 [-3.1, -2.1] / +11.7 [+10.9, +12.5] / +17.4 [+16.6, +18.2] | -5.8 [-6.2, -5.4] / -6.5 [-7.0, -5.9] / -7.0 [-7.6, -6.5] |
| SINTAX, cutoff 0.5 | exclude_0.995 | Species | +0.0 [-0.0, +0.1] / +1.4 [+1.2, +1.6] / +2.3 [+2.1, +2.6] | +0.0 [-0.0, +0.0] / -0.0 [-0.1, +0.1] / +0.0 [-0.1, +0.1] |
| SINTAX, cutoff 0.5 | exclude_0.987 | Genus | -0.6 [-1.1, +0.0] / +18.6 [+17.6, +19.5] / +25.6 [+24.7, +26.5] | -6.1 [-6.5, -5.7] / -6.3 [-6.9, -5.8] / -6.7 [-7.3, -6.1] |
| SINTAX, cutoff 0.5 | exclude_0.987 | Species | +0.0 [-0.0, +0.1] / +1.6 [+1.4, +1.8] / +2.3 [+2.1, +2.5] | -0.0 [-0.0, +0.0] / -0.1 [-0.2, -0.0] / -0.0 [-0.1, +0.1] |
| QIIME 2 VSEARCH consensus (0.51) | include | Genus | -38.4 [-39.5, -37.4] / -9.3 [-10.1, -8.5] / -8.9 [-9.7, -8.0] | = all keys |
| QIIME 2 VSEARCH consensus (0.51) | include | Species | -59.4 [-60.2, -58.6] / -16.2 [-17.2, -15.3] / -14.5 [-15.5, -13.5] | = all keys |
| QIIME 2 VSEARCH consensus (0.51) | exclude_0.995 | Genus | -7.9 [-8.8, -7.1] / +16.9 [+15.9, +17.8] / +25.0 [+24.0, +25.9] | -12.3 [-13.1, -11.5] / -5.7 [-6.5, -4.9] / -5.4 [-6.2, -4.6] |
| QIIME 2 VSEARCH consensus (0.51) | exclude_0.995 | Species | -0.3 [-0.4, -0.2] / +1.1 [+0.9, +1.4] / +1.9 [+1.6, +2.1] | -0.3 [-0.4, -0.3] / -0.6 [-0.8, -0.4] / -0.6 [-0.8, -0.4] |
| QIIME 2 VSEARCH consensus (0.51) | exclude_0.987 | Genus | -6.2 [-7.0, -5.3] / +21.2 [+20.2, +22.2] / +28.6 [+27.7, +29.6] | -12.7 [-13.4, -12.0] / -7.0 [-7.7, -6.2] / -7.3 [-8.1, -6.5] |
| QIIME 2 VSEARCH consensus (0.51) | exclude_0.987 | Species | -0.2 [-0.2, -0.1] / +0.4 [+0.3, +0.6] / +0.6 [+0.4, +0.7] | -0.2 [-0.3, -0.2] / -0.6 [-0.7, -0.4] / -0.6 [-0.7, -0.4] |
| VSEARCH top hit | include | Genus | -2.9 [-3.3, -2.4] / +1.1 [+0.5, +1.6] / +1.7 [+1.2, +2.2] | = all keys |
| VSEARCH top hit | include | Species | +10.5 [+10.1, +11.0] / +19.9 [+19.4, +20.5] / +19.9 [+19.3, +20.4] | = all keys |
| VSEARCH top hit | exclude_0.995 | Genus | +2.2 [+1.8, +2.6] / +18.9 [+18.2, +19.7] / +25.5 [+24.7, +26.2] | -1.4 [-1.7, -1.0] / -1.4 [-1.8, -1.0] / -2.2 [-2.6, -1.8] |
| VSEARCH top hit | exclude_0.995 | Species | +0.2 [+0.1, +0.3] / +3.7 [+3.5, +4.0] / +5.1 [+4.7, +5.4] | +0.2 [+0.1, +0.2] / +0.9 [+0.8, +1.0] / +0.9 [+0.8, +1.1] |
| VSEARCH top hit | exclude_0.987 | Genus | +4.0 [+3.5, +4.5] / +23.9 [+23.0, +24.6] / +30.2 [+29.4, +31.0] | -1.4 [-1.7, -1.1] / -1.6 [-2.0, -1.2] / -2.3 [-2.7, -1.8] |
| VSEARCH top hit | exclude_0.987 | Species | +0.1 [+0.1, +0.1] / +2.2 [+2.0, +2.4] / +2.6 [+2.4, +2.8] | +0.1 [+0.0, +0.1] / +0.3 [+0.2, +0.4] / +0.3 [+0.2, +0.3] |
|   same, N-run references dropped | include | Genus | -38.2 [-39.3, -37.2] / -9.2 [-10.0, -8.4] / -8.9 [-9.7, -8.0] | = all keys |
|   same, N-run references dropped | include | Species | -59.2 [-60.1, -58.4] / -16.0 [-17.0, -15.0] / -14.3 [-15.4, -13.3] | = all keys |
|   same, N-run references dropped | exclude_0.995 | Genus | -7.9 [-8.8, -7.1] / +16.9 [+15.9, +17.9] / +25.1 [+24.1, +26.0] | -12.3 [-13.1, -11.5] / -5.7 [-6.5, -4.9] / -5.4 [-6.1, -4.6] |
|   same, N-run references dropped | exclude_0.995 | Species | -0.3 [-0.4, -0.2] / +1.2 [+0.9, +1.4] / +1.9 [+1.6, +2.1] | -0.3 [-0.4, -0.3] / -0.6 [-0.8, -0.4] / -0.6 [-0.8, -0.4] |
|   same, N-run references dropped | exclude_0.987 | Genus | -6.1 [-6.9, -5.3] / +21.3 [+20.3, +22.3] / +28.8 [+27.8, +29.7] | -12.7 [-13.4, -11.9] / -6.9 [-7.7, -6.2] / -7.3 [-8.1, -6.5] |
|   same, N-run references dropped | exclude_0.987 | Species | -0.2 [-0.2, -0.1] / +0.4 [+0.3, +0.6] / +0.6 [+0.4, +0.7] | -0.2 [-0.3, -0.2] / -0.6 [-0.7, -0.4] / -0.6 [-0.7, -0.4] |
|   top hit, N-run references dropped | include | Genus | -2.9 [-3.3, -2.5] / +1.0 [+0.5, +1.5] / +1.6 [+1.1, +2.1] | = all keys |
|   top hit, N-run references dropped | include | Species | +10.3 [+9.8, +10.8] / +19.8 [+19.3, +20.4] / +19.8 [+19.3, +20.3] | = all keys |
|   top hit, N-run references dropped | exclude_0.995 | Genus | +2.3 [+1.9, +2.7] / +19.0 [+18.2, +19.7] / +25.5 [+24.8, +26.3] | -1.2 [-1.5, -0.9] / -1.3 [-1.7, -0.9] / -2.1 [-2.6, -1.7] |
|   top hit, N-run references dropped | exclude_0.995 | Species | +0.2 [+0.1, +0.3] / +3.7 [+3.5, +4.0] / +5.0 [+4.7, +5.3] | +0.2 [+0.1, +0.2] / +0.9 [+0.8, +1.0] / +0.9 [+0.8, +1.1] |
|   top hit, N-run references dropped | exclude_0.987 | Genus | +4.1 [+3.6, +4.6] / +23.9 [+23.1, +24.7] / +30.3 [+29.5, +31.1] | -1.3 [-1.6, -1.0] / -1.6 [-2.0, -1.1] / -2.2 [-2.7, -1.8] |
|   top hit, N-run references dropped | exclude_0.987 | Species | +0.1 [+0.1, +0.1] / +2.2 [+2.0, +2.3] / +2.6 [+2.4, +2.8] | +0.1 [+0.0, +0.1] / +0.3 [+0.2, +0.4] / +0.2 [+0.2, +0.3] |
| IDTAXA, threshold 60 | include | Genus | -15.3 [-15.9, -14.8] / -26.2 [-26.9, -25.5] / -27.9 [-28.6, -27.2] | = all keys |
| IDTAXA, threshold 60 | include | Species | -14.5 [-14.9, -14.1] / -18.9 [-19.3, -18.4] / -20.4 [-20.9, -20.0] | = all keys |
| IDTAXA, threshold 50 | include | Genus | -10.5 [-11.0, -10.0] / -19.7 [-20.3, -19.1] / -20.6 [-21.2, -20.0] | = all keys |
| IDTAXA, threshold 50 | include | Species | -7.5 [-7.9, -7.1] / -13.2 [-13.6, -12.8] / -15.2 [-15.6, -14.8] | = all keys |
| Kraken 2 (confidence 0) | include | Genus | -26.1 [-26.8, -25.4] / -43.1 [-44.0, -42.3] / -47.0 [-47.8, -46.2] | = all keys |
| Kraken 2 (confidence 0) | include | Species | -13.4 [-13.8, -13.0] / -16.3 [-16.7, -15.9] / -16.5 [-16.9, -16.1] | = all keys |
| Emu, panel as one sample (FL only) | include | Genus | -97.5 [-97.9, -97.1] / -72.9 [-74.0, -71.7] / -65.1 [-66.2, -63.9] | = all keys |
| Emu, panel as one sample (FL only) | include | Species | -98.1 [-98.4, -97.7] / -59.6 [-60.6, -58.6] / -56.6 [-57.6, -55.5] | = all keys |
| Emu, one-read samples (FL only) | include | Genus | -0.9 [-1.2, -0.6] / -2.5 [-3.1, -2.0] / -2.4 [-3.0, -1.8] | = all keys |
| Emu, one-read samples (FL only) | include | Species | +0.2 [+0.0, +0.3] / -0.1 [-0.5, +0.2] / -0.3 [-0.6, +0.1] | = all keys |

### Validation runs (include mode)

| run | rank | pop. acc. | acc. when called |
|---|---|---|---|
| RDP 2.14 official, conf 0.8 | Genus | 79.5 (75.2–84.9) | 93.0 (91.3–94.8) |
| RDP 2.14 official, conf 0.8 | Species | 36.8 (25.4–53.0) | 60.4 (49.4–76.1) |
| RDP 2.14 official, conf 0.5 | Genus | 84.6 (81.2–89.0) | 90.6 (88.5–93.2) |
| RDP 2.14 official, conf 0.5 | Species | 43.4 (31.4–60.6) | 52.0 (40.0–69.0) |
| vsearch SINTAX official, 0.8 | Genus | 65.9 (59.4–74.1) | 92.4 (90.4–94.4) |
| vsearch SINTAX official, 0.8 | Species | 47.4 (42.6–52.8) | 77.7 (77.1–77.9) |
| vsearch SINTAX official, 0.5 | Genus | 78.6 (74.3–83.7) | 88.4 (85.8–91.7) |
| vsearch SINTAX official, 0.5 | Species | 60.7 (57.0–64.4) | 70.4 (69.2–71.4) |
| QIIME 2 classify-sklearn official, conf 0.7 | Genus | 68.8 (63.2–76.4) | 83.3 (78.5–89.4) |
| QIIME 2 classify-sklearn official, conf 0.7 | Species | 25.9 (14.8–43.5) | 45.1 (30.8–67.0) |
| QIIME 2 classify-consensus-vsearch official | Genus | 70.6 (55.5–79.0) | 92.9 (89.5–95.5) |
| QIIME 2 classify-consensus-vsearch official | Species | 28.6 (7.0–40.1) | 67.8 (36.8–85.0) |
| VSEARCH consensus, masking emulation, E empty | Genus | 73.6 (56.7–82.1) | 93.0 (89.6–95.5) |
| VSEARCH consensus, masking emulation, E empty | Species | 30.1 (7.2–41.7) | 68.3 (37.4–85.2) |
| VSEARCH top hit, masking emulation, E empty | Genus | 91.3 (90.6–91.7) | 94.8 (93.8–95.6) |
| VSEARCH top hit, masking emulation, E empty | Species | 75.7 (73.0–77.1) | 76.4 (73.9–78.0) |

### Port or emulation vs the official tool (include mode): % of keys with the same call

| port | panel | threshold | Kingdom | Phylum | Class | Order | Family | Genus | Species |
|---|---|---|---|---|---|---|---|---|---|
| rdp | original | 0.8 | 99.97 | 99.93 | 99.95 | 99.91 | 99.88 | 99.89 | 99.33 |
| rdp | original | 0.5 | 99.99 | 99.88 | 99.86 | 99.77 | 99.69 | 99.47 | 98.10 |
| sintax | original | 0.8 | 98.97 | 98.71 | 98.59 | 98.46 | 98.43 | 98.14 | 96.65 |
| sintax | original | 0.5 | 99.32 | 98.96 | 98.72 | 98.56 | 98.47 | 98.03 | 95.10 |
| q2nb | original | 0.7 | 100.00 | 100.00 | 100.00 | 100.00 | 100.00 | 100.00 | 100.00 |
| vsearch_consensus | original | 0 | 100.00 | 100.00 | 100.00 | 100.00 | 100.00 | 100.00 | 100.00 |
| rdp | kmeans | 0.8 | 99.95 | 99.94 | 99.93 | 99.88 | 99.86 | 99.88 | 99.70 |
| rdp | kmeans | 0.5 | 99.99 | 99.96 | 99.94 | 99.84 | 99.79 | 99.67 | 99.25 |
| sintax | kmeans | 0.8 | 98.61 | 98.15 | 98.08 | 97.78 | 97.52 | 97.69 | 96.13 |
| sintax | kmeans | 0.5 | 99.06 | 98.74 | 98.45 | 98.03 | 97.73 | 97.31 | 94.32 |
| q2nb | kmeans | 0.7 | 100.00 | 100.00 | 100.00 | 100.00 | 100.00 | 100.00 | 100.00 |
| vsearch_consensus | kmeans | 0 | 100.00 | 100.00 | 100.00 | 100.00 | 100.00 | 100.00 | 100.00 |
| rdp | random | 0.8 | 99.95 | 99.95 | 99.94 | 99.87 | 99.84 | 99.87 | 99.72 |
| rdp | random | 0.5 | 100.00 | 99.99 | 99.95 | 99.84 | 99.80 | 99.70 | 99.22 |
| sintax | random | 0.8 | 98.33 | 97.77 | 97.81 | 97.39 | 96.99 | 97.30 | 96.08 |
| sintax | random | 0.5 | 98.96 | 98.58 | 98.25 | 97.62 | 97.07 | 96.58 | 93.49 |
| q2nb | random | 0.7 | 100.00 | 100.00 | 100.00 | 100.00 | 100.00 | 100.00 | 100.00 |
| vsearch_consensus | random | 0 | 100.00 | 100.00 | 100.00 | 100.00 | 100.00 | 100.00 | 100.00 |

## QIIME 2 classifiers vs prFBA

### QIIME 2 vs prFBA, include (self in reference): %, mean over panels (min–max)

| method | Family pop. acc. | Family when called | Genus pop. acc. | Genus when called | Species pop. acc. | Species when called |
|---|---|---|---|---|---|---|
| prFBA consensus (exact-tie, shipped) | 94.0 (92.6–95.9) | 98.1 (97.5–98.7) | 89.4 (86.1–93.9) | 96.4 (95.2–97.9) | 58.6 (53.0–66.4) | 97.8 (96.7–100.0) |
| prFBA anchor (exact-tie) | 89.3 (86.9–92.9) | 92.5 (90.5–95.3) | 85.9 (82.9–90.2) | 89.5 (86.6–93.6) | 70.6 (65.8–77.6) | 71.4 (66.7–78.0) |
| q2 classify-sklearn, full-reference trained | 79.6 (75.8–84.9) | 89.3 (86.4–93.4) | 68.8 (63.2–76.4) | 83.3 (78.5–89.4) | 25.9 (14.8–43.5) | 45.1 (30.8–67.0) |
| q2 classify-sklearn, region-trained | 91.4 (90.0–93.7) | 96.1 (95.4–97.2) | 82.4 (78.1–89.1) | 95.4 (94.2–96.8) | 38.5 (24.7–60.3) | 71.4 (61.2–89.6) |
| q2 classify-consensus-vsearch | 81.1 (73.4–85.3) | 95.7 (94.4–97.0) | 70.6 (55.5–79.0) | 92.9 (89.5–95.5) | 28.6 (7.0–40.1) | 67.8 (36.8–85.0) |

### QIIME 2 vs prFBA, exclude 0.995: %, mean over panels (min–max)

| method | Family pop. acc. | Family when called | Genus pop. acc. | Genus when called | Species pop. acc. | Species when called |
|---|---|---|---|---|---|---|
| prFBA consensus (exact-tie, shipped) | 53.0 (42.9–65.7) | 84.9 (84.5–85.4) | 43.2 (35.5–51.7) | 75.2 (72.6–76.7) | 1.1 (0.4–1.6) | 2.3 (0.7–3.2) |
| prFBA anchor (exact-tie) | 51.2 (41.1–63.7) | 80.9 (80.6–81.0) | 41.7 (34.1–50.0) | 70.3 (68.8–71.1) | 1.6 (0.6–2.4) | 2.2 (0.6–3.1) |
| q2 classify-sklearn, full-reference trained | 67.5 (64.8–69.4) | 84.5 (84.2–84.7) | 49.7 (47.0–51.2) | 72.8 (72.2–73.5) | 0.8 (0.3–1.1) | 1.8 (0.8–2.5) |
| q2 classify-sklearn, region-trained | 81.5 (76.7–84.9) | 92.6 (91.0–93.5) | 61.9 (57.7–64.3) | 86.2 (82.1–88.7) | 1.6 (0.5–2.2) | 4.7 (1.2–7.2) |
| q2 classify-consensus-vsearch | 74.5 (67.7–78.8) | 93.2 (91.1–94.3) | 54.5 (43.8–60.5) | 81.8 (78.5–83.5) | 2.0 (0.1–3.1) | 8.3 (0.6–12.7) |

### QIIME 2 vs prFBA, exclude 0.987 (novel organism): %, mean over panels (min–max)

| method | Family pop. acc. | Family when called | Genus pop. acc. | Genus when called | Species pop. acc. | Species when called |
|---|---|---|---|---|---|---|
| prFBA consensus (exact-tie, shipped) | 46.0 (34.7–61.0) | 83.1 (82.6–83.9) | 35.1 (26.9–45.3) | 70.4 (67.8–72.1) | 0.6 (0.2–1.0) | 1.4 (0.4–2.1) |
| prFBA anchor (exact-tie) | 44.5 (33.4–59.2) | 79.8 (79.3–80.3) | 33.9 (25.9–43.8) | 66.2 (64.3–67.3) | 0.8 (0.3–1.2) | 1.2 (0.3–1.8) |
| q2 classify-sklearn, full-reference trained | 64.7 (61.3–67.1) | 83.8 (83.2–84.2) | 44.4 (41.6–46.0) | 68.8 (68.4–69.2) | 0.5 (0.2–0.7) | 1.3 (0.4–1.8) |
| q2 classify-sklearn, region-trained | 78.9 (74.6–82.0) | 92.3 (90.7–93.2) | 56.8 (52.3–60.0) | 84.5 (79.9–87.2) | 1.5 (0.3–2.4) | 4.5 (0.7–7.6) |
| q2 classify-consensus-vsearch | 73.5 (66.2–78.0) | 92.3 (90.3–93.4) | 49.6 (39.1–55.5) | 78.2 (74.0–80.5) | 0.9 (0.1–1.4) | 4.0 (0.3–6.3) |

### QIIME 2 vs prFBA, exclude 0.995, common support (prFBA record not emptied): %, mean over panels

| method | Family pop. acc. | Family when called | Genus pop. acc. | Genus when called | Species pop. acc. | Species when called |
|---|---|---|---|---|---|---|
| prFBA consensus (exact-tie, shipped) | 70.9 | 84.9 | 60.0 | 75.2 | 1.4 | 2.3 |
| prFBA anchor (exact-tie) | 68.5 | 80.9 | 57.9 | 70.3 | 2.1 | 2.2 |
| q2 classify-sklearn, full-reference trained | 66.2 | 84.4 | 50.5 | 74.1 | 0.8 | 1.8 |
| q2 classify-sklearn, region-trained | 77.8 | 91.1 | 61.8 | 84.9 | 1.3 | 3.0 |
| q2 classify-consensus-vsearch | 70.3 | 91.9 | 52.2 | 82.4 | 0.9 | 4.3 |

### QIIME 2 vs prFBA, exclude 0.987 (novel organism), common support (prFBA record not emptied): %, mean over panels

| method | Family pop. acc. | Family when called | Genus pop. acc. | Genus when called | Species pop. acc. | Species when called |
|---|---|---|---|---|---|---|
| prFBA consensus (exact-tie, shipped) | 68.7 | 83.1 | 55.1 | 70.4 | 0.9 | 1.4 |
| prFBA anchor (exact-tie) | 66.4 | 79.8 | 53.2 | 66.2 | 1.1 | 1.2 |
| q2 classify-sklearn, full-reference trained | 61.7 | 82.7 | 44.3 | 70.6 | 0.5 | 1.1 |
| q2 classify-sklearn, region-trained | 74.3 | 90.2 | 55.6 | 82.4 | 0.7 | 1.8 |
| q2 classify-consensus-vsearch | 67.4 | 90.6 | 46.1 | 78.5 | 0.5 | 2.4 |

### QIIME 2 minus prFBA consensus, population accuracy, percentage points per panel (original / kmeans / random; * = 95% CI over source genomes excludes 0)

| QIIME 2 method | mode | keys | Phylum | Class | Order | Family | Genus | Species |
|---|---|---|---|---|---|---|---|---|
| q2 classify-sklearn, full-reference trained | include | all | -5.3* / -10.0* / -9.8* | -6.9* / -12.4* / -12.3* | -9.2* / -13.7* / -15.1* | -11.0* / -15.3* / -16.9* | -17.5* / -21.4* / -22.9* | -23.0* / -36.8* / -38.2* |
| q2 classify-sklearn, full-reference trained | exclude_0.995 | all | +2.4* / +18.9* / +27.2* | +3.3* / +21.0* / +29.6* | +1.2* / +19.8* / +28.5* | -0.9* / +18.2* / +26.5* | -4.8* / +8.8* / +15.6* | -0.1* / -0.5* / -0.4* |
| q2 classify-sklearn, full-reference trained | exclude_0.995 | common support | -1.5* / -0.6* / -1.5* | -0.7* / +0.5 / +0.3 | -2.7* / -1.5* / -2.1* | -4.7* / -4.0* / -5.6* | -7.6* / -9.8* / -11.1* | -0.1* / -1.0* / -0.9* |
| q2 classify-sklearn, full-reference trained | exclude_0.987 | all | +4.2* / +24.5* / +33.9* | +5.3* / +27.2* / +37.1* | +2.7* / +26.1* / +35.8* | +0.4 / +23.6* / +32.4* | -3.7* / +12.5* / +19.1* | -0.1* / -0.3* / -0.1 |
| q2 classify-sklearn, full-reference trained | exclude_0.987 | common support | -3.0* / -2.2* / -3.2* | -2.3* / -0.9* / -1.0* | -4.7* / -3.4* / -4.0* | -6.7* / -6.2* / -8.0* | -8.7* / -11.1* / -12.4* | -0.1* / -0.7* / -0.6* |
| q2 classify-sklearn, region-trained | include | all | -1.1* / -2.5* / -1.0* | -1.6* / -4.1* / -2.4* | -2.0* / -3.2* / -1.9* | -2.3* / -3.4* / -2.1* | -4.8* / -8.4* / -8.0* | -6.2* / -25.8* / -28.4* |
| q2 classify-sklearn, region-trained | exclude_0.995 | all | +10.9* / +28.0* / +36.6* | +12.4* / +30.8* / +39.9* | +12.2* / +32.3* / +41.9* | +11.0* / +32.4* / +42.0* | +6.0* / +21.3* / +28.8* | +0.1* / +0.5* / +1.0* |
| q2 classify-sklearn, region-trained | exclude_0.995 | common support | +6.9* / +8.2* / +7.4* | +8.0* / +9.1* / +8.6* | +7.8* / +8.5* / +8.0* | +6.7* / +7.4* / +6.3* | +2.8* / +1.8* / +1.0* | +0.1* / -0.4* / -0.2* |
| q2 classify-sklearn, region-trained | exclude_0.987 | all | +13.8* / +34.0* / +43.2* | +15.4* / +37.3* / +46.9* | +15.0* / +39.1* / +48.9* | +13.6* / +37.8* / +47.3* | +7.0* / +25.2* / +33.1* | +0.1* / +0.9* / +1.7* |
| q2 classify-sklearn, region-trained | exclude_0.987 | common support | +6.7* / +7.8* / +6.8* | +7.7* / +8.7* / +8.2* | +7.3* / +7.7* / +7.1* | +6.2* / +6.0* / +4.8* | +1.6* / +0.4 / -0.4 | +0.1* / -0.4* / -0.2* |
| q2 classify-consensus-vsearch | include | all | -9.1* / -4.0* / -3.4* | -12.0* / -5.5* / -5.3* | -17.5* / -7.0* / -7.3* | -22.5* / -8.1* / -8.1* | -38.4* / -9.3* / -8.9* | -59.4* / -16.2* / -14.5* |
| q2 classify-consensus-vsearch | exclude_0.995 | all | +8.8* / +26.0* / +33.7* | +9.0* / +26.1* / +34.1* | +5.8* / +26.7* / +35.4* | +2.0* / +26.7* / +35.9* | -7.9* / +16.9* / +25.0* | -0.3* / +1.1* / +1.9* |
| q2 classify-consensus-vsearch | exclude_0.995 | common support | +4.7* / +6.3* / +5.5* | +4.5* / +3.9* / +2.8* | +1.1* / +2.3* / +1.5* | -2.9* / +0.8* / +0.3 | -12.3* / -5.7* / -5.4* | -0.3* / -0.6* / -0.6* |
| q2 classify-consensus-vsearch | exclude_0.987 | all | +12.1* / +32.7* / +41.4* | +12.4* / +33.4* / +42.3* | +9.1* / +34.7* / +44.1* | +5.2* / +34.0* / +43.3* | -6.2* / +21.2* / +28.6* | -0.2* / +0.4* / +0.6* |
| q2 classify-consensus-vsearch | exclude_0.987 | common support | +4.9* / +6.3* / +5.4* | +4.7* / +3.6* / +2.4* | +1.1* / +1.6* / +0.7* | -3.0* / -0.0 / -0.7* | -12.7* / -7.0* / -7.3* | -0.2* / -0.6* / -0.6* |

### QIIME 2 vs prFBA, genus population accuracy by region, % — include (self in reference)

| method | FullLength16S | V1-V2 | V1-V3 | V3-V4 | V4 | V4-V5 | V4-V5_944R | V7-V9 |
|---|---|---|---|---|---|---|---|---|
| prFBA consensus (exact-tie, shipped) | 97.4 | 90.1 | 92.5 | 88.1 | 84.4 | 87.9 | 88.2 | 88.1 |
| prFBA anchor (exact-tie) | 97.5 | 88.0 | 91.1 | 84.2 | 78.1 | 82.8 | 83.5 | 84.0 |
| q2 classify-sklearn, full-reference trained | 87.4 | 67.1 | 79.6 | 68.8 | 58.1 | 64.3 | 66.8 | 61.2 |
| q2 classify-sklearn, region-trained | 87.4 | 85.6 | 87.9 | 82.3 | 72.8 | 82.6 | 80.7 | 81.0 |
| q2 classify-consensus-vsearch | 76.5 | 72.4 | 74.0 | 70.8 | 62.2 | 69.4 | 71.0 | 69.6 |

### QIIME 2 vs prFBA, genus population accuracy by region, % — exclude 0.995

| method | FullLength16S | V1-V2 | V1-V3 | V3-V4 | V4 | V4-V5 | V4-V5_944R | V7-V9 |
|---|---|---|---|---|---|---|---|---|
| prFBA consensus (exact-tie, shipped) | 53.8 | 50.3 | 51.5 | 41.2 | 36.0 | 37.4 | 38.2 | 39.5 |
| prFBA anchor (exact-tie) | 53.7 | 48.3 | 50.0 | 39.7 | 33.8 | 35.8 | 36.6 | 38.1 |
| q2 classify-sklearn, full-reference trained | 70.8 | 53.6 | 61.6 | 47.0 | 35.2 | 45.1 | 46.0 | 42.0 |
| q2 classify-sklearn, region-trained | 70.8 | 65.5 | 69.9 | 61.2 | 54.4 | 57.6 | 59.9 | 57.8 |
| q2 classify-consensus-vsearch | 62.6 | 57.4 | 60.0 | 54.8 | 50.7 | 49.1 | 51.9 | 51.0 |

### QIIME 2 vs prFBA, genus population accuracy by region, % — exclude 0.987 (novel organism)

| method | FullLength16S | V1-V2 | V1-V3 | V3-V4 | V4 | V4-V5 | V4-V5_944R | V7-V9 |
|---|---|---|---|---|---|---|---|---|
| prFBA consensus (exact-tie, shipped) | 44.9 | 42.7 | 43.9 | 32.2 | 28.0 | 29.5 | 30.4 | 31.6 |
| prFBA anchor (exact-tie) | 44.9 | 41.5 | 43.0 | 31.2 | 26.2 | 28.0 | 29.0 | 30.2 |
| q2 classify-sklearn, full-reference trained | 67.9 | 47.8 | 56.6 | 42.2 | 30.2 | 39.3 | 39.9 | 34.9 |
| q2 classify-sklearn, region-trained | 67.9 | 60.8 | 65.4 | 55.2 | 48.1 | 52.6 | 55.3 | 52.1 |
| q2 classify-consensus-vsearch | 60.8 | 54.8 | 58.3 | 50.6 | 41.9 | 42.4 | 46.5 | 44.3 |

### References kept by q2 extract-reads per region (region-trained classifier)

| region | references | leaves | genera | species | median_len |
|---|---|---|---|---|---|
| V1-V2 | 303255 | 41514 | 5325 | 41514 | 310 |
| V1-V3 | 294237 | 41699 | 5318 | 41699 | 485 |
| V3-V4 | 289241 | 42743 | 5482 | 42743 | 424 |
| V4-V5 | 271190 | 42126 | 5416 | 42126 | 373 |
| V4-V5_944R | 263237 | 41561 | 5373 | 41561 | 411 |
| V4 | 288349 | 42936 | 5456 | 42936 | 253 |
| V7-V9 | 252966 | 40233 | 5324 | 40233 | 377 |
| all_references | 459301 | 51548 | 5787 | 51548 | 1308 |
