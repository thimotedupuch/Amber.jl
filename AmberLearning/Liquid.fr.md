# Une cellule à constante de temps variable

Les [Neural ODE de Chen et al. (2018)](https://arxiv.org/abs/1806.07366)
décrivent la transformation de l’état par un champ de dérivées paramétré.
Dans les [Liquid Time-constant Networks de Hasani et al. (2021)](https://arxiv.org/abs/2006.04439),
des portes modulent la vitesse de cette évolution. Ici, une seule cellule
isole cet effet. La porte dépend uniquement de l’entrée. Les paramètres
restent fixes pendant toute la séquence.

Avec une capacité de 1 F, une tension d’inversion de 1 V et une fuite vers
la masse, on obtient, en unités normalisées,

```math
a = (1 + e^{-u})^{-1}, \quad k = \ell + w a, \quad
\dot v = -\ell v + w a(1-v).
```

Sur chaque palier, la constante de temps vaut $1/k$ et la tension
d’équilibre vaut $wa/k$. Une entrée plus élevée accélère donc la réponse
et relève son équilibre. La source fournit la sigmoïde précalculée.
Des multiplicateurs et des sources de courant commandées réalisent les
produits dans Amber.

## Sensibilités en ligne

En dérivant par rapport à la fuite et au gain, on obtient deux équations
qui évoluent en même temps que la membrane, avec des états initiaux nuls.

```math
\dot s_\ell = -k s_\ell - v, \qquad
\dot s_w = -k s_w + a(1-v).
```

Pour la cible $y$, quatre condensateurs supplémentaires accumulent
$\dot J=(v-y)^2$ et $\dot G_p=2(v-y)s_p$ pour chaque paramètre $p$.
Une source commandée compense le courant de la conductance de polarisation
de chaque accumulateur. Aucun parcours inverse de la trajectoire ni aucune
mise à jour des poids ne sont nécessaires. Le simulateur conserve la trace
pour inspection.

```julia
using AmberLearning
cell = LiquidCell(; leak = 0.7, gain = 1.6)
r = liquid_gradient(cell, [-2.0, 1.5, -0.5, 0.8], [0.2, 0.7, 0.1, 0.5];
                    duration = 0.5, substeps = 32)
r.state, r.sensitivity, r.loss, r.gradient
```

Chaque couple entrée-cible dure ici 0,5 s. Euler implicite utilise la
valeur du palier qui se termine à chaque frontière. Le test compare la
tension et le coût à une récurrence scalaire indépendante, puis les dérivées de l’état et de la perte pour la fuite et le gain à des différences centrées sur cette même grille. Cette vérification
porte sur le problème discrétisé. Augmenter `substeps` réduit l’erreur
temporelle.

## Rétroaction non linéaire

Avec `feedback = κ`, le courant de fuite supplémentaire vaut κv² dans ces
unités normalisées. La dérivée du champ par rapport à v devient −k − 2κv.
Chaque réplique de sensibilité reçoit donc un courant supplémentaire
−2κv sₚ. La réplique de κ reçoit en outre −v². À κ nul, les équations
précédentes s’appliquent aux deux premiers paramètres.

Les multiplicateurs du circuit forment ces produits en continu. Le test
non linéaire utilise la racine positive de l’équation quadratique d’Euler
implicite comme référence indépendante. Il vérifie les trois composantes
du gradient et l’effet d’une inversion de l’ordre des entrées. Cette cellule
est un cas scalaire de Neural ODE. Pour un champ dense comportant n états
et p paramètres, la méthode directe demande en général n × p sensibilités.
