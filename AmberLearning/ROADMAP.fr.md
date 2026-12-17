# AmberLearning — feuille de route de recherche

**Question directrice.** Que peut apprendre un réseau de circuits lorsque le contrôleur ne voit que des signaux mesurables et ne peut agir que par des commandes réalisables ?

**Premier livrable — une bibliothèque de blocs réutilisables dans un circuit Amber.** Un utilisateur doit pouvoir construire un réseau en quelques lignes, remplacer un seul étage par son propre sous-circuit, puis mesurer l’effet du remplacement sans réécrire le protocole d’apprentissage. Deux applications guideront la conception, un réseau résiduel et un détecteur d’ordre temporel. La mémoire oscillatoire servira à vérifier que l’interface accepte aussi les couplages réciproques.

## API du paquet
- [Gradients en circuit](Sequences.fr.md) — modèles temporels RC et liquides, lecture incrémentale locale du DEQ réciproque et lots de séquences Reactant.

- [Navigation](src/navigation.jl) — depuis un chemin Lux ou un indice physique, accéder aux cellules avec `layer_info`, aux paramètres et gradients avec `layer_parameters`, aux tensions avec `observe_layer`. Le parcours inverse passe par `device_origin`.
- [État temporel](src/rc_batch.jl) — `RCStep` conserve les tensions dans l’état LuxCore. La traduction automatique d’une chaîne avec état en circuit adjoint reste à faire.
- [Calibration](src/calibration.jl) — `calibration_step!` sépare programmation, acquisition et calcul du coût. Le [détecteur temporel](src/spiking.jl) conserve ses chemins programmables lors de la compilation. Sur les matrices de Hopfield, le [programmeur](src/programming.jl) vérifie chaque commande par relecture. Le contrôleur utilise les niveaux mesurés et refuse deux perturbations devenues indiscernables. Le détecteur temporel utilise encore une écriture idéale.

## État des travaux et premiers résultats

Les [commandes reproductibles](README.md#circuit-blocks-and-experiments) et les exemples distinguent les modèles numériques réduits, les simulations électriques Amber et les opérations du contrôleur Julia. Les résultats ci-dessous sont des essais de petite taille sous Julia 1.13.1 sur CPU.

| Axe | Disponible | Vérification et limite |
|---|---|---|
| Blocs et Lux | [Traduction récursive](ext/AmberLearningLuxExt.jl) des couches denses, chaînes et connexions additives. [Lecture électrique](src/readout.jl) réutilisable | Sorties comparées à Lux, circuit résiduel audité. Le reçu associe chaque chemin Lux aux cellules correspondantes. Les couches avec état demandent encore une convention de transfert |
| Profondeur | [Comparaison des gradients](examples/adjoint_depth.jl) par couche et différences finies sur la perte du circuit | À largeur 2, pour 1 et 2 blocs, avec ou sans résidu, une mise à jour réduit la perte sur l’échantillon testé. La profondeur limite reste inconnue |
| Temps | [Calibration SPSA](src/calibration.jl) avec quatre conductances indépendantes, paires équilibrées et recherche aléatoire | Graine 42, après 8 étapes et 128 écritures demandées au total pour les quatre synapses, SPSA et poids figés obtiennent 3/6, la recherche aléatoire 5/6 et le réglage manuel 6/6. L’ordre est préencodé par le câblage |
| Reactant | [Trajectoires RC](examples/rc_batch.jl) avec axes indépendants pour les entrées et les constantes de temps | 16 × 9 trajectoires de 1 000 pas compilées. Six comparaisons au transitoire Amber à moins de 1 mV. Le [réseau passif chargé](examples/loaded_rc.jl) respecte aussi ce seuil sur six essais. Le GPU reste à valider |
| Écriture | [Programmation impulsionnelle](src/programming.jl) et option `--pulsed` sur Iris | Graine 41, première époque, 867 impulsions et 1 557 lectures, 22/30 au test contre 5/30 initialement. Avec 10 % de dispersion fixe, 15 % de dispersion par impulsion et un niveau de bruit de lecture, 2 597 impulsions et 3 287 lectures pour 22/30. Sur les 690 consignes successives, 348 niveaux réels manquent la cible quantifiée |
| Phase | [Oscillateurs couplés](examples/phase_pair.jl), corrélation électrique des deux quadratures | Couplages positif, négatif et nul, invariance à une rotation commune. L’amplitude affecte la mesure |
| Propagation d’équilibre profonde | [Deux couches cachées réciproques](examples/deep_equilibrium.jl) et [144 lignes de mesures](examples/results/deep_equilibrium.csv) | Graine 41, 20 ms, β = 0,03, sans bruit, erreur relative du dernier groupe de cellules de 21,37 % en EP simple et de 0,74 % en EP centrée. Pour β = 0,15, l’erreur centrée atteint 18,71 % |
| Affectation temporelle | [Les mêmes quatre chemins pour les deux neurones](examples/spike_assignment.jl) | Inverser les cibles inverse les poids appris par perturbations. Deux ordres reconnus à 0,65 ms après apprentissage à 0,50 ms. Les neurones sont supposés appariés |
| Fréquence et charge | [Résonateurs et trains d’impulsions](examples/signal_codes.jl) | Deux mélanges identifiés sur 8 ms. À charge égale de 0,8 nC, l’intégrateur à fuite termine à 0,174 V ou 0,310 V selon la répartition des impulsions |
| Boucle locale | [Deux cellules à état capacitif](examples/local_learning.jl) | Sur six cycles dans un seul transitoire, la sortie évolue de 0 à 70,8 mV pour une cible de 100 mV. La perte diminue à chaque cycle. Les poids sont volatils et aucune correction ne transite par Julia |
| Apprentissage de phase | [Lecture ajustée puis perturbation d’un couplage](examples/phase_learning.jl) | Sur quatre motifs dégradés, erreur quadratique moyenne de 0,2162 puis 0,1240 et 0,1238. Les trois méthodes restituent déjà tous les signes |
| Mémoire | [Rappel d’un bit retardé](examples/temporal_memory.jl) sur des flux indépendants | À huit pas de retard sur trois graines, la cascade linéaire obtient 70,4 %, les deux groupes non linéaires 65,8 % et la lecture instantanée environ 51 %. Conserver le témoin linéaire pour la suite |

**Priorité expérimentale suivante.** Comparer les lectures locales aux mesures idéales en présence de charge, de bruit et de limites de bande passante. Sur les mêmes flux, la parité entre bit courant et bit précédent atteint 88,9 % avec la cascade à deux constantes de temps et une polarisation de 0,3 avant les limiteurs, contre 52,9 % avec le témoin linéaire. À huit pas, ces deux scores retombent autour de 51 %. Vérifier la robustesse de ce résultat aux tolérances des composants et au bruit de lecture. Sur AB/BA, SPSA produit une double réponse pour une des deux orientations à chaque écart testé. Comparer la perte sur les crêtes à une pénalité explicite sur les doubles réponses et les silences, sans ajuster les hyperparamètres sur les six cas réservés.

## Point de départ

| Existant | Ce qu’on peut déjà vérifier | Prochaine inconnue |
|---|---|---|
| [Modèle Julia](src/software.jl), [extension Reactant](ext/AmberLearningReactantExt.jl) | Calcul par lots et gradient Enzyme du modèle idéal | Quand ce modèle cesse-t-il de prédire une mise à jour utile dans Amber ? |
| [Circuit adjoint](src/adjoint.jl) | Passage aller et retour sur les mêmes conductances, audit, composition séquentielle et résiduelle | À quelle profondeur les erreurs de maintien, de gain et de commutation dominent-elles ? |
| [Hopfield sur Iris](examples/hopfield_iris.jl) | Propagation d’équilibre (EP), lecture locale cadencée, programmation quantifiée pilotée par Julia | Peut-on conserver un signal exploitable dans les couches éloignées de la sortie ? |
| [Mémoire de phase](examples/oscillatory_digits.jl) | Rappel avec couplages calculés par projection | Peut-on apprendre à partir des trajectoires mesurées ? |
| [Ordre des impulsions](examples/spike_order.jl) | Décision temporelle avec conductances fixées à la main | Peut-on identifier les bons réglages à partir des seuls essais ? |

Les résultats et limites des démonstrations sont décrits dans le [README](README.md). Les jalons ci-dessous sont des propositions. Les tailles indiquées servent à dimensionner les premiers essais.

## 1A. Faire des blocs le cœur de l’API utilisateur

### Deux façons de composer les mêmes blocs

Utiliser LuxCore pour les interfaces fonctionnelles et Lux pour la composition des nouvelles architectures. Conserver les constructeurs existants pour la compatibilité. L’extension Lux traduit les couches prises en charge en blocs AmberLearning. MLUtils fournit les lots des exemples.

Conserver la syntaxe de haut niveau déjà disponible pour les chaînes orientées.

```julia
model = Sequential(
    DenseCrossbar(2, 4),
    Residual(DenseCrossbar(4, 4)),
    DenseCrossbar(4, 2; activation=LinearActivation()),
)
```

Ajouter une entrée de bas niveau pour insérer un bloc dans un circuit Amber existant. L’utilisateur fournit les nœuds, les références et les alimentations. Il peut raccorder des composants Amber ordinaires aux bornes exposées. Voici la syntaxe disponible pour les deux premiers blocs, avec deux instances dans le même constructeur de circuit.

```julia
delay = BufferedRC(stages=2, resistance=100e3, capacitance=5e-9)
a = instantiate!(builder, delay; name=:delay_a, input=va, ground=g)
b = instantiate!(builder, delay; name=:delay_b, input=vb, ground=g)

ab = instantiate!(builder, CoincidenceNeuron(); name=:ab,
                  direct=vb, delayed=a.output, threshold=vth, supply=vdd, ground=g)
ba = instantiate!(builder, CoincidenceNeuron(); name=:ba,
                  direct=va, delayed=b.output, threshold=vth, supply=vdd, ground=g)
```

Le même descriptif de retard crée ici deux paires de condensateurs indépendantes. Les sorties restent des nœuds Amber. Le générateur de stimuli, la décision AB/BA et le solveur restent hors du bloc. Un utilisateur peut ainsi remplacer un retard par une ligne RC passive et constater l’effet de charge.

Le [premier exemple de bloc tiers](examples/passive_delay.jl) remplace uniquement le trajet A. Les [blocs temporels](src/blocks.jl) exposent déjà les noms et rôles des ports et les nœuds de mesure. Les [contrats électriques](src/contracts.jl) fournissent les paramètres programmables et une vérification statique des plages et du courant pour les charges connues. Les effets transitoires demandent encore une simulation.

### Contrat minimal pour les auteurs de blocs

| Interface proposée | Engagement de l’auteur |
|---|---|
| `ports(block)` | Décrire bornes nommées, largeur, références, nature électrique et rôles de commande. Documenter plages, charge admissible et convention du signal |
| `instantiate!(builder, block; name, ...)` | Ajouter les composants sous un nom unique, accepter des nœuds existants et retourner les bornes, sondes déclarées et identifiants des paramètres |
| `parameter_specs(block)` | Distinguer valeurs de conception et paramètres programmables, avec unités, bornes et éventuelles contraintes communes. Un bloc fixe peut retourner un ensemble vide |
| Capacités facultatives | Fournir selon le cas un modèle idéal, une transition d’état, un circuit adjoint, une règle locale ou une méthode de programmation. Signaler précisément le chemin du bloc si une capacité demandée manque |

Garder les descriptions immuables, les paramètres entraînables dans une arborescence et l’état physique dans chaque instance simulée. Partager des consignes entre deux instances doit être explicite. Réutiliser physiquement une seule matrice à plusieurs instants exige en outre commutation, stockage et calendrier. Distinguer ces deux coûts dès la première expérience de convolution.

Le câblage électrique général appartient à Amber. Une borne réciproque peut conduire dans les deux sens. La phase est une relation entre signaux et l’impulsion une convention sur une forme d’onde. Pour une composition automatique, vérifier les conventions en plus des dimensions. Exiger un convertisseur explicite entre un courant de colonne et une entrée en tension, ou entre phase et amplitude. Une dérivation charge la source et une somme résiduelle exige un sommateur. Rendre ces composants visibles dans le circuit généré et son audit.

### Catalogue à construire par extraction

| Ordre | Blocs proposés | Première preuve d’utilité |
|---|---|---|
| 1 | `BufferedRC`, `CoincidenceNeuron` | Reconstruire AB/BA avec les deux instances ci-dessus et modifier un seul retard |
| 2 | `Transimpedance`, `SampleHold`, `AnalogSum`, puis adaptation de `DenseCrossbar` | Reconstruire une couche résiduelle et vérifier le maintien sous charge, les horloges et l’audit de l’adjoint |
| 3 | `ProgrammableSynapse`, `LeakyIntegrator`, `ThresholdReset` | Décomposer le neurone de coïncidence pour changer la synapse sans changer le reset |
| 4 | `ReciprocalArray`, `NudgePort`, `LocalAccumulator` | Recomposer un petit réseau EP et retrouver la mesure locale d’une cellule |
| 5 | `QuadratureOscillator`, `ReciprocalCoupler`, `PhaseReadout` | Fermer une boucle à deux oscillateurs et vérifier l’invariance à une rotation commune |

Pour chaque bloc, fournir un exemple autonome, un schéma des ports, les équations ou hypothèses, les limites des sources idéales, un essai sous charge et une fiche des capacités disponibles. Réutiliser les composants élémentaires d’Amber. Ne rendre public un nouveau bloc qu’après avoir identifié son usage autonome.

**Critère de passage.** Un utilisateur extérieur au paquet peut écrire un bloc de retard passif avec les seules fonctions publiques, le substituer à l’une des deux instances et exécuter le même essai. Les tests couvrent les collisions de noms, l’indépendance des états, les incompatibilités de ports et la parité des formes d’onde avec l’exemple d’origine. Un bloc temporel sans gradient doit pouvoir être simulé sans implémenter les méthodes du modèle dense.

## 1B. Établir un protocole expérimental minimal

Extraire d’abord ce qui se répète dans deux exemples. Conserver les fonctions actuelles et ajouter des adaptateurs légers. Une expérience décrit cinq éléments indépendants.

- **Stimulus** — valeurs et unités, forme d’onde, référence, synchronisation, éventuel état initial.
- **Circuit** — topologie compilée, paramètres programmables et état dynamique. Distinguer une remise à zéro, une relaxation et la continuation d’un flux.
- **Lecture** — ports accessibles, fenêtre, résolution, délai et règle en cas de silence, de saturation ou d’absence de stabilisation.
- **Apprentissage** — mesures nécessaires, signal enseignant, calcul local ou externe et mémoire requise entre phases.
- **Écriture** — commande demandée, état effectivement obtenu, coût de vérification. Interdire à la règle de lire l’état interne exact si le protocole ne prévoit aucune mesure de cet état.

Exemple de boucle Julia proposée, à éprouver avant de figer une API publique.

```julia
stimulus = encode(codec, sample, rng)
trial = run_trial!(plant, stimulus, protocol)
obs = measure(readout, trial)
commands = update!(learner, obs, label)
receipt = program!(plant, commands)
```

Un essai peut contenir plusieurs phases. Pour une règle embarquée, le contrôleur peut se limiter à déclencher les phases et l’écriture. Conserver les traces complètes dans un canal de diagnostic distinct. Tester qu’en les masquant on obtient les mêmes commandes. Enregistrer graines, partition des données, paramètres du solveur, état initial et calendrier des phases.

**Critère de passage.** Rejouer les cas nominaux Iris et AB/BA avec les mêmes décisions et les mêmes mesures aux tolérances des tests existants. Vérifier aussi qu’un nouvel essai réinitialisé ne dépend pas du précédent.

## 2A. Mesurer la profondeur utile

Partir du [MLP adjoint](examples/adjoint_mlp.jl). Construire un petit problème de régression à partir d’un réseau enseignant fixe. Choisir une largeur de 4 puis 8 et des profondeurs de 1, 2, 4 et 8 blocs. Comparer chaînes simples et résiduelles à plage de sortie comparable. Signaler le coût des sommateurs et surveiller la saturation des branches.

Pour chaque point de fonctionnement, confronter trois objets sur les mêmes entrées et les mêmes conductances.

1. Le gradient Enzyme du modèle idéal.
2. Le signal de mise à jour lu dans le circuit adjoint.
3. La variation de la perte **du circuit** par différences finies centrées sur quelques directions aléatoires. Refaire la mesure à plusieurs pas, sur des conductances continues loin des bornes, en réinitialisant chaque essai. Pour les niveaux discrets, mesurer directement le gain d’une écriture autorisée.

Mesurer par couche le cosinus entre gradients, leur rapport de normes et les amplitudes des signaux. Signaler les normes quasi nulles séparément. Vérifier surtout si le pas proposé réduit effectivement la perte après programmation. Balayer d’abord la durée des phases puis, séparément, les résistances des interrupteurs et les limites des amplificateurs. Raffiner le pas temporel et les tolérances sur les échecs avant de les attribuer au circuit.

**Décision.** Si l’allongement des phases restaure la descente, chiffrer le prix en latence. Si seules les premières couches échouent, essayer une sortie auxiliaire locale et mesurer le coût des signaux enseignants supplémentaires. Garder les configurations en échec comme tests de diagnostic.

## 2B. Apprendre une fonction temporelle sans rétropropagation

Utiliser le [détecteur existant](src/spiking.jl). Garder les deux chemins RC et rendre programmables les conductances synaptiques. Commencer par une calibration avec désaccord entre composants. L’ordre est déjà inscrit dans le câblage, donc réussir ce test démontrerait une adaptation des poids. Pour tester ensuite l’apprentissage de la tâche elle-même, fournir aux deux sorties la même banque de retards et tirer au sort l’affectation des classes.

- Générer des paires AB et BA de mêmes amplitudes, charges et instants triés. Décaler l’origine temporelle. Réserver des intervalles et des réalisations de composants pour le test. Définir à l’avance une zone d’ambiguïté autour de la simultanéité.
- Commencer avec deux lectures de crête des membranes sur une fenêtre fixe. Définir une perte sur la marge signée entre la bonne et la mauvaise sortie. Comptabiliser ces détecteurs de crête dans l’interface. Évaluer séparément la décision par impulsions, y compris les doubles réponses et les silences.
- En Julia, tirer un vecteur de signes aléatoires, essayer deux perturbations opposées des conductances sur le même stimulus, puis corriger les poids selon la différence des pertes (SPSA). Restaurer l’état dynamique entre essais. Journaliser les écritures de perturbation et de restauration. Si les deux commandes donnent le même niveau, augmenter le pas ou déclarer la mesure inexploitable.
- Comparer au réglage manuel, à une initialisation figée et à une recherche aléatoire de même budget. Un témoin recevant seulement la charge intégrée de chaque entrée doit rester au hasard sur les paires équilibrées.

**Décision.** Tracer la réussite en fonction de l’écart temporel et du nombre d’écritures. Si les crêtes s’améliorent sans améliorer les décisions, passer à une perte sur les premiers fronts avec pénalité explicite pour absence de réponse. Si le coût d’écriture domine, tester une trace locale de coïncidence modulée par une récompense globale. Compter aussi le condensateur de trace et sa durée de rétention.

## 3. Fermer progressivement la boucle physique

Prendre [Iris](src/hopfield.jl) comme banc de validation. Décrire chaque expérience par le lieu du calcul de l’erreur, de l’accumulation et de l’écriture. Une lecture locale suivie d’une moyenne dans Julia constitue un apprentissage hybride.

| Étape | Action du contrôleur | Vérification |
|---|---|---|
| A. Référence | Applique une consigne quantifiée comme aujourd’hui | Retrouver les résultats existants |
| B. Écriture impulsionnelle | Choisit polarité, durée et nombre d’impulsions, puis relit | Mesurer saturation, asymétrie, dispersion et tentatives par mise à jour |
| C. Accumulation locale | Distribue les phases et la cible, déclenche une écriture depuis une grandeur conservée par cellule | Comparer signe et amplitude aux mesures de B, puis entraîner sans exporter la matrice des corrections |

Commencer B avec une loi comportementale bornée, documentée comme hypothèse. Valider une cellule isolée, puis une petite matrice avec cellules non sélectionnées. Introduire séparément variations fixes de fabrication, bruit de lecture et variabilité d’écriture. Réserver toute affirmation sur un composant réel à un modèle calibré.

Pour l’EP profonde, ajouter une couche cachée réciproque et revalider la fonction d’énergie et la stabilité avant de réutiliser l’estimateur centré. Balayer conjointement amplitude de perturbation, temps de relaxation et bruit. Mesurer l’écart au gradient de la perte libre par couche. Comparer EP simple et centrée à budget de temps simulé égal, récupération comprise.

## 4. Explorer des architectures propres aux signaux

| Représentation | Expérience discriminante | Témoin ou risque |
|---|---|---|
| Phase relative | Coupler deux groupes d’oscillateurs, entraîner d’abord une lecture des corrélations de phase, puis quelques couplages par perturbation | Comparer à la projection fixe sur des dégradations inédites. Faire tourner la référence et les entrées ensemble |
| Fréquence | Identifier deux tons dans un mélange avec un banc de résonateurs et une lecture d’enveloppe | Comparer à un filtrage numérique de même durée d’observation. Compter le temps d’établissement |
| Durée ou densité d’impulsions | Alimenter une même cellule intégratrice à charge égale avec des trains différents | Mesurer quand fuite et saturation rendent les codes distinguables |
| État dynamique continu | Utiliser un réservoir RC non linéaire à lecture entraînable pour restituer un bit après un délai variable | Comparer à une lecture instantanée et à une ligne à retard linéaire. Séparer les séquences d’entraînement et de test |

**Priorité après AB/BA.** Étudier le réservoir, puis une cascade de deux réservoirs à constantes de temps différentes. Comparer à un seul réservoir de même nombre d’états. Cela teste si une hiérarchie temporelle apporte un bénéfice à ressources comparables. Pour la phase, commencer par une lecture en quadrature et mesurer le verrouillage. Une orbite périodique exige une justification spécifique avant d’y appliquer une règle dérivée pour un équilibre statique.

## 5. Organiser le calcul et les comparaisons

- **Julia** orchestre les expériences, les états, les mesures et les mises à jour. Réutiliser la topologie compilée lorsque les paramètres modifiables le permettent. Tester la parité avec une régénération complète.
- **Enzyme** fournit les références différentiables et les gradients de modèles réduits. Pour les fronts, documenter toute approximation lisse et vérifier son effet sur les décisions du circuit à seuil.
- **Reactant** compile le modèle idéal et les trajectoires RC à pas fixe avec deux axes indépendants pour les échantillons et les variations de composants. Le transfert d’état de `RCStep` a été testé sur CPU. Étendre cette validation au GPU et aux circuits non linéaires. Valider sur des trajectoires Amber hors calibration, y compris près des seuils. Mesurer compilation, transferts et exécution séparément.
- **Amber** reste la référence de simulation du circuit choisi. Profiler assemblage, résolution, sauvegarde des traces et reprogrammation avant d’investir dans une autre voie d’accélération.

Pour chaque comparaison, publier qualité sur données réservées, dispersion sur plusieurs graines, taux d’échec numérique, temps physique simulé, temps machine, nombre de lectures et d’écritures et volume échangé avec Julia. Pour l’énergie, intégrer la puissance aux alimentations explicitement modélisées et lister les éléments exclus. Avec des sources comportementales sans alimentation représentée, le bilan du système complet reste inconnu.

## Suivi des premières contributions

1. **Blocs.** Les cinq familles du catalogue ont une première implémentation. Mesurer aussi la charge capacitive et les marges dynamiques des interfaces. Le contrôle actuel couvre le régime continu de quelques charges.
2. **Composition.** Les chemins Lux sont conservés dans le manifeste audité. Étendre la traduction aux couches avec état et rendre l’inspection hiérarchique accessible depuis les schémas.
3. **Profondeur.** Le balayage exporte les mesures par couche et direction. Il accepte des limites de tension, la résistance des interrupteurs et les écritures à un niveau adjacent. Vérifier la robustesse sur plusieurs graines avant de fixer une profondeur pratique.
4. **Temps.** L’affectation des sorties est désormais apprise sur une banque commune. Comparer les règles à budget d’écriture égal sur plusieurs graines et augmenter la diversité des intervalles.
5. **Interface commune.** [Acquisition](src/acquisition.jl) sépare les observations des traces pour Iris et AB/BA. Ajouter les délais et la résolution des instruments. Tester la boucle avec un dispositif réel quand un accès sera disponible.
6. **Écriture.** Les signaux locaux peuvent être intégrés sur condensateur dans la dernière phase. La moyenne des minibatches et le pilotage des écritures restent dans Julia. Le circuit à deux cellules conserve son état et écrit localement entre les cycles. Étendre cette méthode aux matrices réciproques puis aux minibatches. Les dispersions supposées devront être calibrées expérimentalement.

Garder en intégration continue les cas minuscules et reproductibles. Exécuter les balayages multi-graines séparément avec export des paramètres et résultats bruts. Choisir la prochaine architecture selon le premier facteur limitant mesuré, qu’il s’agisse du transport du signal, de la mémoire, de l’écriture ou du coût de simulation.
