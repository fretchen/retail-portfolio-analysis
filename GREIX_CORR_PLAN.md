# GREIX Correlation Analysis — Refaktorierungsplan

**Version:** 2026-03-25  
**Status:** Warte auf Freigabe  
**Ziel-Notebook:** `notebooks/housing/03b_greix_correlation.ipynb`  
**Literatur-Notebook:** `notebooks/housing/00b_corr_literature.ipynb`  

**Ziel:** Markt und wichtigste Cluster mit Fehlerbalken identifizieren.

---

## Motivation

Der bisherige Ansatz (Bootstrap-Median → Ward-Clustering) hat zwei Schwächen:

1. **Keine Eigenwert-Korrektur**: Bootstrap-Median der Stichprobenkorrelationen korrigiert
   die Marčenko-Pastur-Spreizung nicht. Mit $c = p/n \approx 0.5$ sind die geschätzten
   Korrelationen systematisch verzerrt.

2. **Kein Marktfaktor**: Clustering auf Brutto-Korrelation mischt gemeinsamen Marktzyklus
   und strukturelle Stadt-Ähnlichkeit. Es ist unklar, was die Cluster wirklich aussagen.

**Neuer Ansatz:** Ledoit-Wolf Shrinkage → PCA → Marktfaktor-Zerlegung → Pipeline-Bootstrap.

---

## Entscheidungen (fixiert)

| Frage | Entscheidung |
|-------|-------------|
| Zeitraum | Maximale gemeinsame Überschneidung aller Städte (≈ 43 Quartale, wie bisher) |
| Bootstrap-Typ | I.i.d.-Resample (Standard; $B = 500$) |
| PCs für Bereinigung | Nach Scree-Plot + North-Regel bestimmt — mindestens PC1 |
| Marktfaktor-Formel | Rang-1-Abzug (Algebra) |

---

## Datengrundlage

- **Quelle:** NB01-Exporte (`data/housing/greix_price_index_quarterly.csv`)
- **Panel:** $p \approx 22$ Städte, $n \approx 43$ Quartale (maximale Überschneidung)
- **Renditen:** Log-Renditen $r_{it} = \ln(P_{it}/P_{i,t-1})$, Eigentumswohnungen (ETW)
- **Konzentration:** $c = p/n \approx 0.5$

---

## Schritt 1 — Ledoit-Wolf Shrinkage

**Methode:** `sklearn.covariance.LedoitWolf` (linearer Shrinkage, LW 2004).

- Input: Rendite-Matrix $R \in \mathbb{R}^{n \times p}$
- Output: $\hat{\Sigma}_{\text{LW}}$ — gut konditionierte Kovarianzmatrix
- Korrelationsmatrix: $\hat{\rho}_{ij} = \hat{\sigma}_{ij} / \sqrt{\hat{\sigma}_{ii} \hat{\sigma}_{jj}}$

**Diagnostik (Ausgabe als Tabelle):**
- Konditionszahl $\kappa(S)$ vs. $\kappa(\hat{\Sigma}_{\text{LW}})$
- Shrinkage-Intensität $\hat{\alpha}$ (`.shrinkage_`-Attribut)

**Plot:** Heatmap Sample-Korrelation vs. LW-Korrelation nebeneinander.

---

## Schritt 2 — PCA auf Shrinkage-Kovarianz

Eigenzerlegung von $\hat{\Sigma}_{\text{LW}}$, Eigenwerte absteigend sortiert:
$$\hat{d}_1 \geq \hat{d}_2 \geq \ldots \geq \hat{d}_p$$

**Plot 1 — Scree-Plot:** Eigenwerte + kumulative erklärte Varianz (Linien bei 70/80/90%).

**Plot 2 — PC1-Loadings:** Bar-Chart $u_{i,1}$ pro Stadt, farbig nach Region.  
Hypothese: Alle Loadings positiv und ähnlich groß → PC1 = allgemeiner Marktfaktor.

**Entscheidung aus diesem Schritt:** Wie viele PCs robustifizieren die Bereinigung?  
→ Bestätigung durch North-Regel in Schritt 4.

---

## Schritt 3 — Marktfaktor-Bereinigung

Entferne die $k$ größten PCs (mindestens PC1) aus der Shrinkage-Kovarianz:

$$\hat{\Sigma}_{\text{resid}} = \hat{\Sigma}_{\text{LW}} - \sum_{j=1}^{k} \hat{d}_j \, u_j u_j'$$

Konvertierung zur Residualkorrelationsmatrix $\hat{R}_{\text{resid}}$.

**Plot:** Heatmap $\hat{R}_{\text{LW}}$ vs. $\hat{R}_{\text{resid}}$ — zeigt wie viel
Korrelation der Marktfaktor erklärt.

---

## Schritt 4 — Pipeline-Bootstrap (B = 500, i.i.d.)

**Ziel:** Fehlerbalken auf Eigenwerte und PC-Loadings — validiert Marktfaktor und
zeigt welche PCs stabil identifizierbar sind.

**Algorithmus:**
```
Für b = 1, ..., 500:
  1. Ziehe n Quartale mit Zurücklegen (i.i.d.)
  2. LedoitWolf().fit(R_b) → Σ̂_b
  3. Eigenzerlegung → d̂_b, U_b
  4. Vorzeichen-Fixierung: PC1-Loading Frankfurt > 0
```

**Outputs:**

| Größe | Visualisierung |
|-------|----------------|
| Eigenwerte $\hat{d}_i^{(b)}$ | Scree-Plot mit 5%–95%-Band + North-Regel-Schwellen |
| PC1-erklärte Varianz | Histogramm über $B$ Resamples |
| PC1-Loadings $u_{i,1}^{(b)}$ | Bar-Chart ± Fehlerbalken (95%-CI) pro Stadt |
| PC2-Loadings (falls North-Regel bestätigt) | Analog |
| $\hat{R}_{\text{resid}}$ Bootstrap-Unsicherheit | Heatmap der Std.-Abw. pro Paar |

**North-Regel** (North et al. 1982) — annotiert direkt im Scree-Plot:
$$|\hat{d}_j - \hat{d}_{j+1}| > \hat{d}_j \cdot \sqrt{2/n}$$
Für $n = 43$: Schwelle $\approx 21.6\%$ relative Lücke.  
Gibt an, welche PCs statistisch trennbar — und damit interpretierbar — sind.

---

## Schritt 5 — Export

| Datei | Inhalt |
|-------|--------|
| `greix_lw_corr.csv` | Ledoit-Wolf Korrelationsmatrix ($p \times p$) |
| `greix_residual_corr.csv` | Residualkorrelationsmatrix nach PC-Abzug |
| `greix_pca_loadings.csv` | PC1–PCk Loadings pro Stadt |
| `greix_bootstrap_ci.csv` | 5%/95%-CI der Eigenwerte + PC1-Loadings |

---

## Notebook-Struktur (03b nach Refaktorierung)

```
## 0. Imports & Konfiguration
## 1. Daten laden (NB01-CSVs)
## 2. Ledoit-Wolf Shrinkage
   - Konditionszahl + Shrinkage-Intensität
   - Heatmap Sample vs. LW
## 3. PCA auf Shrinkage-Kovarianz
   - Scree-Plot + kumulative Varianz
   - PC1-Loadings (alle Städte)
## 4. Marktfaktor-Bereinigung
   - Residualkorrelation (Rang-k-Abzug)
   - Heatmap LW vs. Residual
## 5. Pipeline-Bootstrap (B=500)
   - Scree-Plot mit Bootstrap-Bändern + North-Regel
   - Eigenwert-Trennbarkeit (Tabelle)
   - PC1-Loadings ± CI
   - Residualkorrelation ± Std.-Abw.
## 6. Export
```

---

## Abhängigkeiten & Konsistenz

| Notebook | Rolle |
|----------|-------|
| NB01 | Liefert Rendite-Panel → unverändert |
| **NB03b** | **Wird vollständig refaktoriert** |
| NB04/NB05 | Übernehmen LW-Kovarianz + PCA-Loadings |
| NB05/NB06 | Nutzen bereits `LedoitWolf` — vollständig konsistent |

`LedoitWolf` aus `sklearn.covariance` ist bereits in `src/rpa/allocation.py`,
NB05 und NB06 aktiv. Kein neuer Methodenbruch.

---

## Zurückgestellte Erweiterungen (nicht implementieren)

Diese Punkte sind methodisch sinnvoll, aber nicht Teil der initialen Implementierung.
Sie werden hier festgehalten für spätere Iterationen.

### E1 — Ward-Clustering auf Residualkorrelation
- Ward-Linkage auf $d_{ij} = \sqrt{(1 - \hat{\rho}^{\text{resid}}_{ij})/2}$
- Silhouette-Score zur Clusterzahl-Wahl
- Cluster-Zugehörigkeitsmatrix ($p \times k$) aus Bootstrap: Häufigkeit jeder Stadt
  pro Cluster über $B$ Resamples — zeigt Stabilität der Zuordnung
- Ausgabe: `greix_city_clusters.csv`

### E2 — Block-Bootstrap
- Blocklänge 4 Quartale, korrigiert saisonale Autokorrelation
- Vergleich der Bootstrap-CIs mit i.i.d.-Resample aus Schritt 4

### E3 — Jackknife Einflussanalyse
- Leave-one-out über Städte: identifiziert "Hebelpunkte" die PC1-Struktur treiben
- 22 Durchläufe, trivial im Aufwand
- Relevant wenn PC1-Loadings auffällig heterogen oder einzelne Städte dominant
