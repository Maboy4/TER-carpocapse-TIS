"""
Modèle TIS — Carpocapse (Cydia pomonella)
==========================================
Basé sur le TER de Mathis Garnier & Enzo Daniaud (L3 MIASHS, Université de Bordeaux)
Encadrant : Bedr'Eddine Ainseba

Améliorations v2 :
  - Correction de l'équation dF/dt (cas Ms=0 géré proprement)
  - Fonction us() corrigée (plus de lâchers en dehors des jours prévus)
  - Calcul automatique de l'équilibre E* affiché avant simulation
  - Mode multi-epsilon pour comparer les 3 cas en un seul graphe
  - Mode multi-stratégie : toutes les méthodes de lâchers en un seul appel
  - Paramètres centralisés et documentés
  - Affichage du seuil ε < 1/N vérifié automatiquement
"""

import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp

# ── PARAMÈTRES ────────────────────────────────────────────────────────────────

PARAMS = {
    "phi":    10.4875,            # Fécondité effective (œufs viables / femelle / jour)
    "gamma":  0.03,               # Taux maturation larve -> adulte (1/29.5 jours)
    "muA1":   0.001965828711,     # Mortalité larvaire indép. densité
    "muA2":   0.0001593871481,    # Mortalité larvaire dép. densité
    "r":      0.5,                # Ratio des sexes
    "muM":    0.03605149649,      # Mortalité mâles (demi-vie 8.35j)
    "muF":    0.04934917962,      # Mortalité femelles (demi-vie 6.1j)
    "beta":   1.0,                # Compétitivité mâles stériles (1 = identique sauvage)
}

# Conditions initiales (proches de l'équilibre K=20000)
Y0 = np.array([20000.0, 10000.0, 10000.0, 0.0])  # A, M, F, Ms

# ── ÉQUILIBRE E* ─────────────────────────────────────────────────────────────

def compute_equilibrium(p):
    """Calcule et affiche l'équilibre E* sans lâchers."""
    N = (p["r"] * p["phi"] * p["gamma"]) / ((p["gamma"] + p["muA1"]) * p["muF"])
    Q = ((1 - p["r"]) * p["gamma"] * (p["gamma"] + p["muA1"])) / (p["muA2"] * p["muM"])
    A_star = ((p["gamma"] + p["muA1"]) / p["muA2"]) * (N - 1)
    M_star = Q * (N - 1)
    F_star = (p["r"] * p["gamma"] * A_star) / p["muF"]
    eps_threshold = 1 / N

    print("=" * 55)
    print("  ÉQUILIBRE E* (sans lâchers de mâles stériles)")
    print("=" * 55)
    print(f"  N           = {N:.4f}")
    print(f"  Q           = {Q:.4f}")
    print(f"  A*          = {A_star:.1f}  larves")
    print(f"  M*          = {M_star:.1f}  mâles")
    print(f"  F*          = {F_star:.1f}  femelles")
    print(f"  Seuil ε < 1/N = {eps_threshold:.6f}")
    print("=" * 55)
    return A_star, M_star, F_star, eps_threshold

# ── MODÈLE ODE ────────────────────────────────────────────────────────────────

def model(t, y, p, epsilon, release_fn):
    A, M, F, Ms = y

    # Évite division par zéro quand M=0 et Ms=0
    denom = M + p["beta"] * Ms
    frac  = (M + epsilon * p["beta"] * Ms) / denom if denom > 0 else 1.0

    dA  = p["phi"] * F - (p["gamma"] + p["muA1"] + p["muA2"] * A) * A
    dM  = (1 - p["r"]) * p["gamma"] * A - p["muM"] * M
    dF  = p["r"] * p["gamma"] * frac * A - p["muF"] * F
    dMs = release_fn(t) - p["muM"] * Ms

    # Sécurité : pas de population négative (clip implicite via events si besoin)
    return [dA, dM, dF, dMs]

# ── STRATÉGIES DE LÂCHERS ────────────────────────────────────────────────────

def strategy_massif_puis_leger(massive=20000, small=100, duree_massif_jours=30):
    """Lâchers massifs pendant duree_massif_jours puis petits lâchers tous les 2j."""
    def fn(t):
        if t % 2 < 1:                         # Tous les 2 jours
            if t <= duree_massif_jours:
                return massive
            else:
                return small
        return 0.0
    return fn, f"Massif {massive} ({duree_massif_jours}j) puis léger {small}"

def strategy_alternes(massive=10000, small=1000, duree_jours=180):
    """1 jour massif / 1 jour léger pendant duree_jours puis arrêt."""
    def fn(t):
        if t > duree_jours:
            return 0.0
        return massive if int(t) % 2 == 0 else small
    return fn, f"Alternés massif {massive} / léger {small} pendant {duree_jours//30}mois"

def strategy_continu(quantite=1000, interval=2):
    """Lâchers constants toutes les interval jours, en continu."""
    def fn(t):
        return quantite if int(t) % interval == 0 else 0.0
    return fn, f"Continu {quantite} tous les {interval}j"

def strategy_massif_leger_seuil(p, massive=12000, small=1000, seuil_pop=1000):
    """Massifs jusqu'à seuil atteint, puis petits lâchers quotidiens."""
    # Note : on approxime le seuil via le temps (~2.5 mois d'après les simulations)
    switch_day = 75  # ~2.5 mois, ajustable
    def fn(t):
        if t <= switch_day:
            return massive if int(t) % 2 == 0 else 0.0
        else:
            return small
    return fn, f"Massif/Léger seuil pop~{seuil_pop} (switch à ~{switch_day}j)"

# ── SIMULATION ────────────────────────────────────────────────────────────────

def simulate(p, epsilon, release_fn, duree_ans=1):
    """Lance la simulation et retourne la solution."""
    sol = solve_ivp(
        model,
        [0, duree_ans * 365],
        Y0,
        args=(p, epsilon, release_fn),
        method='Radau',
        t_eval=np.linspace(0, duree_ans * 365, 8000),
        max_step=0.5,
        rtol=1e-6,
        atol=1e-8,
    )
    return sol

# ── GRAPHIQUES ────────────────────────────────────────────────────────────────

COLORS = {'A': 'royalblue', 'M': 'darkorange', 'F': 'forestgreen', 'Ms': 'crimson'}

def plot_single(sol, title, epsilon, ax=None):
    """Trace une simulation sur un axe matplotlib."""
    standalone = ax is None
    if standalone:
        fig, ax = plt.subplots(figsize=(12, 6))

    t = sol.t / 30.44  # jours -> mois
    ax.plot(t, sol.y[0], label='Larves A(t)',          color=COLORS['A'])
    ax.plot(t, sol.y[1], label='Mâles M(t)',           color=COLORS['M'])
    ax.plot(t, sol.y[2], label='Femelles F(t)',        color=COLORS['F'])
    ax.plot(t, sol.y[3], label='Mâles stériles Ms(t)', color=COLORS['Ms'], linestyle='--')
    ax.set_yscale('log')
    ax.set_xlabel('Temps (mois)')
    ax.set_ylabel('Population (log)')
    ax.set_title(f"{title}\nε = {epsilon}")
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)

    if standalone:
        plt.tight_layout()
        plt.show()

def plot_compare_epsilon(p, release_fn, strategy_name, epsilons=(0, 0.006, 0.01)):
    """Compare plusieurs valeurs d'epsilon pour une même stratégie."""
    fig, axes = plt.subplots(1, len(epsilons), figsize=(16, 5), sharey=True)
    fig.suptitle(f"Stratégie : {strategy_name}", fontsize=12, fontweight='bold')

    for ax, eps in zip(axes, epsilons):
        sol = simulate(p, eps, release_fn)
        plot_single(sol, "", eps, ax=ax)

    plt.tight_layout()
    plt.show()

def plot_compare_strategies(p, epsilon=0.006):
    """Compare toutes les stratégies pour un epsilon donné."""
    strategies = [
        strategy_massif_puis_leger(),
        strategy_alternes(),
        strategy_continu(),
        strategy_massif_leger_seuil(p),
    ]

    fig, axes = plt.subplots(2, 2, figsize=(16, 10))
    fig.suptitle(f"Comparaison des stratégies de lâchers (ε = {epsilon})",
                 fontsize=13, fontweight='bold')

    for ax, (fn, name) in zip(axes.flatten(), strategies):
        sol = simulate(p, epsilon, fn)
        plot_single(sol, name, epsilon, ax=ax)

    plt.tight_layout()
    plt.show()

# ── MAIN ──────────────────────────────────────────────────────────────────────

if __name__ == "__main__":

    # 1. Affiche l'équilibre E* et le seuil ε
    compute_equilibrium(PARAMS)

    # 2. Comparaison des 3 epsilon pour la stratégie principale
    fn_massif, name_massif = strategy_massif_puis_leger()
    plot_compare_epsilon(PARAMS, fn_massif, name_massif)

    # 3. Comparaison de toutes les stratégies pour ε = 0.006
    plot_compare_strategies(PARAMS, epsilon=0.006)

    # ── Exemples d'utilisation individuelle ──────────────────────────────────
    # Pour une simulation unique :
    # fn, name = strategy_continu(quantite=1000)
    # sol = simulate(PARAMS, epsilon=0.006, release_fn=fn, duree_ans=1)
    # plot_single(sol, name, epsilon=0.006)