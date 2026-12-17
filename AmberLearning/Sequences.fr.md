# Gradients sur des séquences analogiques

## Quel calcul demander au circuit ?

| Modèle | État | Perte | Signal mesuré |
|---|---|---|---|
| [SSM diagonal](src/state_space.jl) | Plusieurs modes RC | Moyenne temporelle de la demi-erreur quadratique | Tensions finales des accumulateurs de poids et de log τ |
| [Neural ODE liquide](Liquid.fr.md) | Une membrane à fuite variable | Intégrale de l’erreur quadratique | Tensions finales des accumulateurs de fuite, gain et rétroaction |
| [DEQ réciproque](DEQ.fr.md) | Équilibre statique | Demi-erreur quadratique sur les sorties | Réponse petit signal des carrés de tension locaux |

Les pertes ont des normalisations différentes. Sur un horizon T, diviser
la perte liquide et ses gradients par 2T pour adopter la convention du SSM.
Les deux modèles temporels démarrent déchargés et conservent leur état entre
les paliers. Le DEQ traite un équilibre isolé. Enchaîner des équilibres
indépendants ne lui donnerait aucune mémoire de séquence.

## États parallèles à plusieurs échelles

Les [modèles d’espace d’état diagonaux](https://arxiv.org/abs/2206.11893)
motivent ici un cas restreint à des pôles réels négatifs. Pour une entrée u,
chaque mode obéit à τᵢ dxᵢ/dt = u − xᵢ. Une somme pondérée produit la sortie
z = Σ wᵢ xᵢ. Sur un palier de durée h, la récurrence exacte est
xᵢ ← xᵢ + (1 − exp(−h/τᵢ))(u − xᵢ).

```julia
using AmberLearning
m = RCStateSpace([1e-3, 3e-3], [0.8, -0.2])
u = [0.2, -0.3, 0.1]
target = [0., 0.1, -0.1]
trial = sequence_gradient(m, u, target, 1e-3; substeps = 400)
trial.loss, trial.gradient.weights, trial.gradient.logtau
```

La sensibilité sᵢ = ∂xᵢ/∂log τᵢ vérifie τᵢ dsᵢ/dt = xᵢ − u − sᵢ.
Le circuit matérialise chaque sᵢ par une branche RC commandée. Un
multiplicateur et un intégrateur par paramètre accumulent (z − cible)xᵢ/T
et (z − cible)wᵢsᵢ/T. Pour obtenir ∂L/∂τᵢ, diviser par τᵢ.
La structure diagonale évite de répliquer toutes les sensibilités croisées.
Ces répliques supposent des constantes de temps appariées. La fuite des
accumulateurs devient significative pour des horizons proches de 10⁴ s.

## Simulation parallèle

```julia
import Reactant
batch = Float32[0.2 -0.3 0.1; -0.5 0 0.1]
x, initial = map(Reactant.to_rarray, (batch, zeros(Float32, 2, 2)))
run = compile_sequence(m, 1e-3, x, initial)
first_chunk = run(x, initial)
second_chunk = run(x, first_chunk.state)
```

Les lignes sont des séquences indépendantes. La sortie est échantillonnée
en fin de palier. Le même exécutable accepte des lots de même forme et de
même précision avec de nouvelles valeurs. Les constantes et les poids sont
fixés à la compilation. Le chemin Reactant calcule la propagation avant.
Le circuit Amber calcule les gradients continus en intégrant aussi entre
les dates d’échantillonnage. Une perte évaluée seulement en fin de palier
ne constitue donc pas une référence correcte pour ces gradients.

Le [test analytique](test/sequence_gradient.jl) intègre exactement les
produits d’exponentielles sur chaque palier avant de prendre des différences
centrées. La validation porte sur deux modes et trois paliers. Elle ne
mesure ni la robustesse au bruit ni le coût matériel de longues séquences.
