# Entraînement des réseaux analogiques

Ce document reprend les pistes du paragraphe 18. Il décrit des travaux futurs.
Les blocs électriques de plasticité décrivent une dynamique locale pendant
la simulation. Ils ne constituent pas une méthode d’optimisation du réseau.

## Distinguer les variables avant d’entraîner

| Catégorie | Exemple | Quand la valeur peut changer |
|---|---|---|
| Paramètre de fabrication | Géométrie d’un transistor | Conception |
| Paramètre programmable | Conductance mémorisée | Écriture avec limites de plage et de résolution |
| Commande en fonctionnement | Courant de polarisation | Pendant l’expérience, sous contrainte de bande passante |
| État électrique | Charge, flux, tension de mémoire temporaire | Selon les équations du circuit et les conditions initiales |
| Calibration | Correction d’offset | Lors d’une procédure de mesure et de réglage |
| Variation non contrôlée | Dispersion locale, température ambiante | Selon le composant, l’environnement et le temps |

Une commande partagée est une seule variable reliée à plusieurs dispositifs.
Des composants de même valeur nominale peuvent avoir des dispersions distinctes.
Pour une séquence, préciser les états conservés, les signaux de remise à zéro
et la durée de stabilisation avant la première mesure.

## Méthodes à étudier

| Méthode | Adaptation envisagée | Vérification |
|---|---|---|
| Xavier | Dimensionner les gains selon les nombres d’entrées et de sorties, puis tenir compte des impédances | Mesurer la variance des tensions et courants entre étages chargés |
| He | Adapter le gain au taux de conduction des redresseurs | Mesurer saturation, fraction de neurones actifs et dispersion des amplitudes |
| Initialisation orthogonale | Réaliser des rotations avec des étages différentiels | Examiner les valeurs singulières du transfert réel à plusieurs fréquences |
| Limitation des gradients | Borner les mises à jour après conversion dans des coordonnées comparables | Suivre les déplacements en unités physiques et la fréquence de limitation |
| Entraînement avec quantification | Simuler les niveaux programmables et les erreurs d’écriture pendant la passe avant | Évaluer les composants effectivement programmés |
| Entraînement avec bruit | Définir la densité spectrale, la bande et les corrélations des sources | Tester de nouvelles réalisations du bruit et la convergence en pas de temps |
| Entraînement avec dispersion | Fixer les écarts locaux pour toute la durée de vie simulée d’un exemplaire | Mesurer le rendement sur des exemplaires indépendants |
| Monte-Carlo | Échantillonner séparément les variations globales, locales et temporelles | Rapporter médiane, quantiles et taux d’échec sur des tirages réservés |
| Élagage structuré | Supprimer des branches ou des canaux puis recompiler | Contrôler les chemins DC, le gain, la stabilité et les économies réelles |
| Distillation | Utiliser un enseignant numérique sur les mêmes entrées et instants de mesure | Comparer les erreurs après adaptation des unités et de la latence |
| Matériel dans la boucle | Programmer, mesurer puis mettre à jour à partir des lectures réelles | Suivre dérive, répétabilité, coût de programmation et écart à la simulation |
| Propagation à l’équilibre | Comparer les états libres et faiblement contraints d’un système compatible | Vérifier les hypothèses énergétiques, la stabilité et l’accord avec l’adjoint |
| Alignement de rétroaction | Ajouter des chemins de retour fixes ou approximatifs | Mesurer leur influence sur le calcul direct et l’alignement des gradients |
| Apprentissage local | Définir les signaux accessibles à chaque synapse et les mécanismes d’écriture | Vérifier la localité, la rétention et le bornage des paramètres |
| Auto-supervision | Construire des objectifs de prédiction temporelle ou de reconstruction | Contrôler la causalité, les fuites entre séquences et le coût de la cible |

## Protocole commun

Comparer à topologie et stimuli identiques une référence nominale, une version
entraînée et une version recalibrée. Séparer jeux de données, exemplaires de
fabrication et réalisations du bruit entre entraînement et évaluation.
Conserver les échecs de convergence dans le bilan. Rapporter la qualité de
la tâche, les délais de réponse et les marges électriques. Une estimation
d’énergie complète exige des modèles d’alimentation des étages actifs, des
commandes et de la lecture. Les sources commandées idéales ne les fournissent pas.
