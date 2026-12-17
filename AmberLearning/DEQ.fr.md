# Gradient physique d’un modèle à équilibre profond

Le modèle suit le principe des [DEQ de Bai, Kolter et Koltun](https://arxiv.org/abs/1909.01377).
Les tensions libres (v) résolvent simultanément les équations de Kirchhoff
`F(v,g,x) = 0`. La différentiation implicite évite de dérouler la relaxation.
Les populations cachées et les sorties interagissent dans les deux sens.

```julia
using AmberLearning
net = HopfieldCrossbar(1, (2, 2), 1; centered=true, probes=1:14)
net = program_memristors(net, collect(range(20e-6, 150e-6; length=14)))
r = deq_gradient(net, [0.35], [0.14])
r.loss, r.gradient
```

## Pourquoi le même circuit suffit

Soient P la sélection des sorties, y la cible, G la conductance de référence
et J la jacobienne de F par rapport aux tensions libres. Pour la perte
`L = ‖Pv − y‖² / 2`, l’adjoint vérifie `Jᵀ λ = Pᵀ(Pv − y)`.
Une cellule réciproque apporte à J une matrice symétrique de Laplacien.
Les diodes et les résistances de fuite ajoutent des termes diagonaux positifs.
Après élimination des tensions imposées, J est donc symétrique définie positive.
Cette justification ne s’étend pas à un réseau arbitraire d’amplificateurs dirigés.

À horloge nulle, le port signé ne charge pas les sorties. Pour une commande
s = β × horloge, il ajoute `s G Pᵀ(Pv − y)` au bilan des courants.
La réponse statique u = dv/ds satisfait donc `Ju = −G Pᵀ(Pv − y)`,
soit `u = −G λ`. Chaque cellule lit localement

```text
∂L/∂(gᵢⱼ/G) = (vᵢ − vⱼ)(uᵢ − uⱼ).
```

Les rails imposés ont une réponse incrémentale nulle. Pour obtenir la dérivée
par siemens, diviser le résultat par G. La dérivée porte sur la conductance
continue au niveau programmé, sans différencier l’arrondi du programmateur.

Amber calcule le point libre puis la réponse petit signal à 0 Hz du même
circuit avec une excitation unitaire de l’horloge. Le solveur petit signal
recalcule son point de polarisation. En laboratoire, on pourrait mesurer
la composante en phase avec une modulation faible et lente puis la normaliser
par son amplitude et β.

Dans Amber, chaque sonde comporte déjà un multiplicateur qui forme le carré
de la tension aux bornes de la cellule. Sa réponse petit signal vaut directement
deux fois le produit recherché, à un facteur β près. Julia lit ces sorties
et les divise par 2β. Seules les cellules de `probes` sont lues, dans leur
ordre déclaré. Avec `diagnostics=true`, Julia reconstruit en plus le produit
à partir des tensions internes de tous les neurones. Cette seconde voie sert
à la vérification. La simulation à 0 Hz représente la limite statique du
petit signal. Elle ne modélise ni démodulateur physique ni bruit de mesure.

## Lien avec la propagation à l’équilibre

Le produit local est la dérivée en zéro de la demi-chute de tension au carré.
`equilibrium_step` en estime la valeur par différence centrée à ±β, avec un
biais d’ordre β² pour une réponse régulière. Voir [Scellier et Bengio](https://arxiv.org/abs/1602.05179)
et [Kendall et al. sur les circuits résistifs non linéaires](https://arxiv.org/abs/2006.01981).

Le test compare les 16 composantes d’un réseau à deux populations cachées et
deux sorties à des différences centrées de perte, en déplaçant chaque cellule
d’un niveau de programmation dans chaque sens. Il vérifie aussi l’accord avec
la propagation centrée et l’annulation du gradient quand la cible égale la sortie.

## À quelle vitesse lire la réponse ?

Sur le réseau de 16 cellules du [test](test/deq.jl), on garde la polarisation
libre et on fait varier la fréquence de l’excitation petit signal. On compare
la partie réelle des 16 réponses locales, divisée par 2β, à la différence
finie centrée sur un niveau de programmation. L’erreur rapportée est la
norme euclidienne de la différence divisée par celle de la référence.

| Fréquence | Erreur relative de la composante en phase |
|---:|---:|
| 0 Hz | 3,99 × 10⁻⁷ |
| 1 Hz | 1,06 × 10⁻⁶ |
| 10 Hz | 8,19 × 10⁻⁵ |
| 100 Hz | 8,12 × 10⁻³ |
| 1 kHz | 0,504 |
| 10 kHz | 1,022 |

La propagation centrée en transitoire, avec β = 0,02, des phases de 5 ms
et 100 pas par phase, donne une erreur relative de 2,02 × 10⁻⁴ sur ce cas.
Ces valeurs ne définissent aucune bande passante universelle. À fréquence
non nulle, les capacités déphasent le signal et modifient sa composante en
phase. Le démodulateur, son temps d’intégration et le bruit restent à modéliser.

Après avoir chargé LinearAlgebra et Amber en tête de fichier, dans la portée du test qui définit `net`, `x`,
`y` et `reference`, les deux fonctions internes ci-dessous appliquent les
mêmes tensions de polarisation que `deq_gradient`.

```julia
cc = AmberLearning._hopfield_targets(net, AmberLearning._hopfield_inputs(net, x), y)
excited = Amber.with_parameters(cc, "NudgeClock.ac" => 1.0)
freq = [0., 1., 10., 100., 1000., 10000.]
ac = Amber.small_signal(excited, freq; source = :NudgeClock)
relative(g) = norm(g - reference) / norm(reference)
for (i, f) in enumerate(freq)
    measured = [AmberLearning._measure(ac, Symbol(:cell_square_, k), i) /
                (2net.beta) for k in net.probes]
    @show f relative(real.(measured))
end
@show relative(equilibrium_trace(net, x, y; initial = :discharged).gradient)
```
