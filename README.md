# Contrôle des ravageurs par introduction de mâles stériles — TER L3

**Mémoire de L3 — Travail d'Étude et de Recherche (TER)**
Université de Bordeaux — Licence MIASHS

**Auteurs :** DANIAUD Enzo, GARNIER Mathis
**Tuteur :** AINSEBA Bedr'Eddine

---

## Problématique

> *Peut-on contrôler des ravageurs par introduction de mâles stériles ?*

Ce projet étudie la **Technique de l'Insecte Stérile (TIS)** appliquée au *Carpocapse des pommes* (*Cydia pomonella*), l'un des ravageurs les plus problématiques des cultures de pommiers et poiriers.

---

## Description du projet

La TIS consiste à relâcher des mâles rendus stériles par radiations ionisantes. Lors de l'accouplement avec des femelles sauvages, les œufs n'éclosent pas, entraînant un déclin progressif de la population.

### Modèle entomologique

Le modèle est un système d'équations différentielles ordinaires (EDO) à 4 variables :

| Variable | Description |
|----------|-------------|
| A(t) | Nombre de larves/nymphes |
| M(t) | Nombre de mâles adultes fertiles |
| F(t) | Nombre de femelles fertiles adultes |
| Ms(t) | Nombre de mâles stériles relâchés |

**Équations du modèle :**

```
dA/dt  = φ·F − (γ + μA1 + μA2·A)·A
dM/dt  = (1−r)·γ·A − μM·M
dF/dt  = r·γ·[(M + ε·β·Ms)/(M + β·Ms)]·A − μF·F
dMs/dt = us(t) − μM·Ms
```

### Paramètres biologiques du Carpocapse

| Paramètre | Description | Valeur |
|-----------|-------------|--------|
| φ | Fécondité effective par femelle | 10.4875 |
| γ | Taux de maturation larve → adulte | 0.03 (1/29.5 j) |
| μA1 | Mortalité larvaire indép. densité | 0.001966 |
| μA2 | Mortalité larvaire dép. densité | 0.0001594 |
| r | Ratio des sexes | 0.5 |
| μF | Mortalité des femelles | 0.04935 (demi-vie 6.1 j) |
| μM | Mortalité des mâles | 0.03605 (demi-vie 8.35 j) |
| β | Compétitivité des mâles stériles | 1 |

---

## Structure du dépôt

```
.
├── TER_carpo.py      # Simulation Python du modèle TIS
├── TER_PDF.pdf       # Mémoire complet (rapport écrit)
└── README.md
```

---

## Installation et utilisation

### Prérequis

```bash
pip install numpy matplotlib scipy
```

### Lancer les simulations

```bash
python TER_carpo.py
```

Le script produit automatiquement :
1. L'**équilibre E\*** du modèle sans lâchers (affiché dans le terminal)
2. Une **comparaison des 3 valeurs d'ε** (fertilité résiduelle : 0, 0.006, 0.01) pour la stratégie principale
3. Une **comparaison des 4 stratégies de lâchers** pour ε = 0.006

### Stratégies de lâchers simulées

| Stratégie | Description |
|-----------|-------------|
| Massif puis léger | 20 000 mâles stériles / 2j pendant 1 mois, puis 100 / 2j |
| Alternés | 10 000 un jour / 1 000 le suivant, pendant 6 mois puis arrêt |
| Continu | 1 000 mâles stériles toutes les 2 jours en continu |
| Massif/Léger à seuil | 12 000 jusqu'au seuil de population ~1000, puis 1 000 / jour |

### Personnalisation

Pour lancer une simulation unique avec des paramètres personnalisés :

```python
from TER_carpo import PARAMS, strategy_continu, simulate, plot_single

fn, name = strategy_continu(quantite=5000)
sol = simulate(PARAMS, epsilon=0.006, release_fn=fn, duree_ans=2)
plot_single(sol, name, epsilon=0.006)
```

---

## Résultats principaux

- La TIS est **efficace** pour réduire la population de Carpocapse dans toutes les configurations testées.
- La stratégie **Massif/Léger à seuil** est la plus performante : elle réduit les femelles à moins de 1 en 8–9 mois et maintient un contrôle durable avec peu de mâles stériles.
- La **fertilité résiduelle (ε)** a un impact limité sur la vitesse de réduction lorsque ε < 1/N ≈ 0.01003.
- Sans relâchements continus, la population revient à l'équilibre après quelques mois.

---

## Références clés

- Dumont Y., Duprez M. (2023). *Modeling the impact of rainfall and temperature on sterile insect control strategies in a Tropical environment.* Journal of Biological Systems.
- Anguelov R., Dumont Y., Lubuma J. (2012). *Mathematical modeling of sterile insect technology for control of anopheles mosquito.* Computers & Mathematics with Applications.
- Kuyulu A., Genc H. (2019). *Biology and Laboratory Rearing of Codling Moth, Cydia pomonella.* Turkish Journal of Agricultural and Natural Sciences.
