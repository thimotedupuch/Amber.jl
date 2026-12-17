#let ink = rgb("#102f42")
#let sea = rgb("#00786e")
#let rust = rgb("#b84428")
#let mist = rgb("#eaf4f1")
#let sans = "Noto Sans"
#set document(title: "Apprendre dans le circuit", author: "AmberLearning — cahier de recherche")
#set page(paper: "a4", margin: (x: 22mm, top: 23mm, bottom: 21mm),
 header: context if counter(page).get().first() > 1 {
   set text(font: sans, size: 8pt, fill: sea, weight: "bold")
   [AMBERLEARNING #h(1fr) ÉLECTRONIQUE  /  APPRENTISSAGE]
   line(length: 100%, stroke: .6pt + sea)
 }, footer: context if counter(page).get().first() > 1 {
   set text(font: sans, size: 8pt, fill: ink)
   line(length: 100%, stroke: .45pt + ink)
   [CAHIER DE RECHERCHE    ·    DÉCEMBRE 2026 #h(1fr) #counter(page).display("1")]
 })
#set text(font: "Libertinus Serif", lang: "fr", fill: ink, size: 12.6pt)
#set par(justify: true, leading: .68em, spacing: .95em)
#show raw: set text(font: "DejaVu Sans Mono", size: 9.5pt)
#show raw.where(block: true): it => block(fill: rgb("#f2f5f7"), inset: 10pt, width: 100%, radius: 3pt, it)
#show heading.where(level:1): set text(font: sans, size: 22pt, weight: "bold", fill: ink)
#show heading.where(level:2): set text(font: sans, size: 13pt, fill: sea)
#show link: set text(fill: sea)
#let tag(s) = text(font: sans, size: 9pt, weight: "bold", fill: rust, tracking: 1pt, s)
#let chap(group, title) = {
 pagebreak()
 tag(group)
 heading(level: 1, title)
}
#let note(title, body) = block(width: 100%, inset: 11pt, fill: mist, stroke: (left: 2pt+sea), [
 #text(font:sans, size:10pt, weight:"bold",fill:sea,title) #v(3pt)
 #body
])
#let tab(cols, ..cells) = {
 set text(font:sans,size:9pt)
 set par(justify:false,leading:.52em)
 table(columns:cols, stroke:none, inset:7pt, fill: (_,y)=> if y==0 {ink} else if calc.odd(y){mist} else {rgb("#f6f7f8")}, ..cells.pos().enumerate().map(((i,c))=> if i < cols.len(){text(fill:white,weight:"bold",c)}else{c}))
}
#let flow(..items) = block(width:100%,above:10pt,below:10pt, [
 #set text(font:sans,size:9pt,weight:"bold")
 #align(center,items.pos().map(x=>box(fill:mist,inset:7pt,radius:3pt,x)).join(text(fill:rust)[  ⟶  ]))
])
#let cap(s) = block(above:4pt,below:11pt,text(font:sans, size:8.6pt, fill:sea,s))
#let wave(f,col,w,h) = {
 for i in range(120) {
   let p(j) = (w*j/120,h*(.5-.44*f(j/120)))
   place(top+left,line(start:p(i),end:p(i+1),stroke:(paint:col,thickness:1.55pt,cap:"round")))
 }
}
#let plot(f,g,h:39mm) = block(width:100%,height:h,clip:true,[
 #for j in range(5) {place(top+left,dy:h*j/4,line(length:100%,stroke:.45pt+rgb("#bed5d6")))}
 #wave(f,sea,166mm,h)
 #wave(g,rust,166mm,h)
])
#let th(x) = (calc.exp(2*x)-1)/(calc.exp(2*x)+1)
#tag[AMBERLEARNING   /   ÉTUDE TECHNIQUE]
#v(20mm)
#text(font:sans, size:38pt, weight:"bold")[Apprendre dans\ le circuit]
#v(6mm)
#text(size:20pt)[Du calcul analogique aux réseaux profonds\ qui exploitent leur dynamique physique]
#v(18mm)
#plot(x=>calc.sin(12*x)*calc.exp(-1.3*x), x=>th(2*calc.sin(12*x))*calc.exp(-.6*x),h:54mm)
#v(7mm)
#text(font:sans, size:11pt, fill:sea)[Crossbars et codages temporels  /  Gradients locaux\ Modèles implicites  /  Séquences  /  Réseaux de Kolmogorov–Arnold]
#v(1fr)
#tag[CAHIER DE RECHERCHE    ·    12 / 2026]
#pagebreak()
#tag[MODE D’EMPLOI]
#v(5pt)
#text(font:sans,size:22pt,weight:"bold")[Parcours de lecture]
#v(4pt)
Pour concevoir un circuit, commencer par les interfaces. Pour choisir une règle d’apprentissage, partir des observables. Pour étudier les KAN, la cinquième partie peut se lire indépendamment.
#block([
#set text(size:11pt)
#set par(leading:.4em,spacing:.55em)
#outline(title:none,depth:1)
])
#note[Statut des résultats][Les mesures citées proviennent de simulations ou du banc numérique joint. Les montages proposés sont identifiés dans le texte. Les courbes de principe sont tracées à partir de leurs équations. Aucun résultat de fabrication n’est revendiqué.]

#chap[01   /   FONDEMENTS][Que doit calculer le circuit ?]
Un capteur produit une tension dont l’histoire récente permet de distinguer deux gestes. Une première équipe numérise le signal, le découpe en fenêtres, puis entraîne un réseau dense. Une deuxième équipe raccorde le capteur à des filtres de constantes de temps différentes et entraîne leur somme pondérée. À précision égale, laquelle a conçu le meilleur système ?

La réponse dépend du moment où la décision doit être disponible. Si le premier pic déclenche une action, attendre la fin d’une fenêtre change la tâche. Si le capteur a une impédance élevée, les filtres modifient la tension qu’ils observent. Comparer les seuls produits matriciels masquerait ces deux différences.

== Trois contrats à écrire avant de simuler
#tab((.85fr,1.55fr,1.25fr),[Contrat],[Question à trancher],[Mesure utile],
[Information],[Quel aspect du signal porte la cible ?],[Erreur, latence, ordre],
[Électricité],[Qui fournit le courant et quelle charge voit-il ?],[Excursion, impédance],
[Apprentissage],[Quelles grandeurs peut-on lire et modifier ?],[Lectures, écritures, dérive])
Un modèle réduit décrit une relation idéale. Un schéma impose en plus les lois de conservation et les charges. Un prototype ajoute le bruit, les dispersions et les limites des instruments. Un accord entre deux niveaux est une hypothèse testée sur un domaine précis.

== Une convention pour les équations
Les minuscules désignent des signaux instantanés, les lettres capitales des matrices ou des composants. Les gradients sont des vecteurs colonnes. Une tension qui représente un nombre est rapportée à une tension de référence. Une conductance $G$ représente par exemple un poids $G/G_0$. Cette convention évite de confondre une dérivée par siemens avec une dérivée par unité de poids.

#note[Fil conducteur][Suivre la grandeur physique depuis le capteur jusqu’à la cellule qui se programme. À chaque conversion, identifier la précision perdue, l’énergie consommée et la dépendance temporelle introduite.]

#chap[01   /   FONDEMENTS][Une colonne, trois opérations]
Appliquons des tensions $v_j$ à des conductances $G_j$ qui se rejoignent sur un nœud de potentiel $u$. Les sources sont supposées idéales et les interconnexions sans résistance. La loi des nœuds donne immédiatement
$ i = sum_j G_j (v_j-u) = sum_j G_j v_j - u sum_j G_j . $
Le dernier terme est souvent traité comme une erreur. Sa valeur dépend du dispositif qui termine la colonne. Ce choix suffit à changer la primitive de calcul.

#align(center)[#box(width:145mm,height:41mm,[
#for i in range(3) {
 let x = 20mm + 38mm*i
 place(top+left,dx:x - 5mm, text(size:11pt)[$v_#(i+1)$])
 place(top+left,dx:x,dy:6mm,line(angle:90deg,length:24mm))
 place(top+left,dx:x - 8mm,dy:11mm,box(width:16mm,height:12mm,fill:mist,stroke:sea+.8pt,align(center+horizon)[$G_#(i+1)$]))
 place(top+left,dx:x - 1mm,dy:29mm,circle(radius:1mm,fill:ink))
}
#place(top+left,dx:20mm,dy:30mm,line(length:108mm))
#place(top+left,dx:128mm,dy:26mm,box(inset:4pt,fill:mist)[$u$])
#place(top+left,dx:42mm,dy:33mm,text(size:9pt)[vers le circuit de lecture →])
])]
#cap[Fig. 1  —  Une colonne résistive. Toutes les cellules voient le même potentiel de sortie.]
== Maintenir, laisser flotter ou intégrer
Une transimpédance maintient $u$ près d’une référence. Pour une masse virtuelle, la sortie vaut idéalement $-R_f sum_j G_j v_j$. La tension d’erreur résiduelle est multipliée par la conductance totale de la colonne.

Une charge de conductance $G_L$ impose au contraire
$ u = frac(sum_j G_j v_j, G_L+sum_j G_j). $
À haute impédance, la sortie devient une moyenne pondérée. Avec deux branches de 20 et 80 µS alimentées à 1 et 0 V, elle atteint 0,2 V. Une charge de 100 µS la ramène à 0,1 V.

Enfin, une capacité donne $C dot(u)=sum_j G_j(v_j-u)$. La tension finale dépend des rapports de conductance, le temps d’établissement de leur somme. Deux colonnes ayant la même réponse statique peuvent donc mémoriser des histoires différentes.

#chap[01   /   FONDEMENTS][Le prix de l’interface]
Une résistance négative ne figure pas dans une grille de conductances passives ordinaires. Pour représenter des poids signés, une solution consiste à soustraire deux courants. Si la conversion courant–tension a pour module $R_T$, la convention de signe peut être choisie pour obtenir
$ W = R_T (G^+ - G^-). $
Ajouter la même conductance aux deux branches laisse le poids inchangé. Cela augmente pourtant le courant commun, la chute dans les interconnexions et parfois le bruit. La représentation électrique possède donc un degré de liberté absent du modèle numérique.

== Un exemple de dimensionnement
Prenons 128 entrées à 0,2 V, chacune reliée à une branche de 50 µS. Si tous les courants ont le même sens, le courant de ligne atteint 1,28 mA. Une transimpédance de 1 kΩ demanderait 1,28 V de sortie. Un étage limité à 0,8 V sature avant la soustraction si celle-ci est effectuée en aval.

#flow[Branches ±][Lecture des courants][Soustraction][Activation]
#cap[Fig. 2  —  Une faible différence finale peut cacher deux signaux intermédiaires écrêtés.]
Une solution consiste à soustraire les courants avant une conversion à grand gain. Une autre consiste à diviser les lignes en groupes et à sommer ensuite. La première impose un bon appariement. La seconde ajoute des chemins de lecture.

== Quand peut-on supprimer le TIA ?
Si la couche suivante accepte un courant, un convoyeur ou une entrée à faible impédance peut suffire. Si la grandeur utile est une charge, on peut intégrer directement. Si la moyenne pondérée est désirée, une entrée à haute impédance convient. Dans chaque cas, il faut recalculer la loi électrique de l’ensemble chargé.

#note[Essai discriminant][Mesurer la sortie avec et sans l’étage suivant, puis répéter en augmentant simultanément les deux conductances d’une paire différentielle. Une variation révèle une dépendance au mode commun que la matrice idéale ignore.]

#chap[01   /   FONDEMENTS][Amplitude, durée et ordre]
Pour une entrée positive $x$ comprise entre zéro et un, on peut fixer la durée et appliquer $V_0 x$, ou fixer l’amplitude et appliquer $V_0$ pendant $T x$. Si le potentiel de collecte reste constant à zéro, la seconde méthode donne
$ Q_i = integral_0^T i_i(t) dif t = V_0 T sum_j G_(i j) x_j . $
Une impulsion rectangulaire de 0,2 V pendant 2 µs sur 10 µS fournit 4 pC. Sur 20 pF, cela représenterait 0,2 V. Si le condensateur est lui-même le nœud de collecte, une telle excursion invalide l’hypothèse de tension constante. La solution exponentielle donne alors environ 0,126 V pour une branche initialement déchargée.

== Où loger la précision ?
Sur une pleine échelle de 1 V, un pas de huit bits vaut environ 3,9 mV. Sur une fenêtre de 1 µs, il vaut 3,9 ns. Le choix dépend du bruit en tension, de la gigue, des fronts et du temps de décision. En modulation de largeur, doubler la résolution à horloge constante peut imposer de doubler la fenêtre.

#plot(x=>if x > 0.12 and x < 0.34 {.8}else{0},x=>if x > 0.58 and x < 0.8 {.8}else{0},h:28mm)
#cap[Fig. 3  —  Deux impulsions de même aire, A en vert et B en orange. L’ordre ne survit pas à une intégration globale commutative.]
== Quand le temps est la donnée
Pour reconnaître AB et BA, retarder A puis mesurer sa coïncidence avec B produit une grandeur sensible à l’ordre. Une deuxième voie symétrique traite BA. La largeur de la réponse du retard détermine les intervalles tolérés. Il faut tester des écarts temporels absents de l’apprentissage et compter séparément les doubles déclenchements et les silences.

Un encodage par phase exige une référence commune ou une lecture différentielle. Le produit moyenné de deux sinusoïdes synchrones vaut $A B cos(Delta phi)/2$. Une variation d’amplitude peut alors imiter une variation de similarité.

#chap[02   /   APPRENDRE][Où se fait l’apprentissage ?]
Considérons une matrice qui sort de fabrication. Sa réponse dépend du composant programmé, de ses voisins et de la température. Optimiser sur une copie numérique moyenne peut produire une bonne initialisation. La décision de poursuivre sur le matériel dépend de la part de l’erreur qui est reproductible sur cet exemplaire.

#tab((1.05fr,1fr,1.3fr),[Organisation],[Propagation avant],[Origine de la correction],
[Préentraînement],[Modèle idéal],[Dérivée du modèle],
[Simulation dispersée],[Famille de modèles],[Moyenne sur les tirages],
[Boucle hybride],[Dispositif réel],[Modèle différentiable ou mesures],
[Gradient en circuit],[Dispositif réel],[Signaux internes accessibles],
[Écriture locale],[Dispositif réel],[Commande appliquée à la cellule])
Une distinction importante traverse ces lignes. Une tension proportionnelle à un gradient ne dit rien du nombre d’impulsions nécessaires pour déplacer la conductance correspondante. On peut disposer d’un gradient entièrement local et utiliser un optimiseur numérique.

== Un partage du travail
Dans l’apprentissage tenant compte de la physique décrit par Wright et ses coauteurs [1], le système physique fournit les activations tandis qu’un modèle différentiable sert à la rétropropagation. Pour qu’une mise à jour soit utile, il peut suffire que la direction estimée ait un produit scalaire positif avec le vrai gradient. Des prédictions précises de la sortie ne garantissent pas cette propriété.

Tester une direction $d$ exige deux évaluations autour du même point. Si $L(theta-epsilon d)$ dépasse régulièrement $L(theta+epsilon d)$ alors que $d$ est le gradient prévu, l’orientation locale mérite d’être réexaminée. Le pas doit être assez grand pour franchir la quantification.

#note[Mesure et diagnostic][Garder les traces internes pour comprendre un échec. Fournir au contrôleur uniquement les grandeurs qu’un instrument autorisé pourrait lire. Cette séparation rend les comparaisons entre règles d’apprentissage interprétables.]

#chap[02   /   APPRENDRE][SPSA et les deux évaluations]
Supposons que seule la perte soit mesurable. On tire un signe indépendant par paramètre, regroupé dans $Delta$. Les deux copies de l’expérience utilisent le même exemple, la même cible et le même état initial. Pour une perturbation d’amplitude $c$, l’estimateur de Spall [2] s’écrit
$ hat(g)_i = frac(L(theta+c Delta)-L(theta-c Delta),2c) Delta_i . $
Pour une fonction régulière, un développement centré donne
$ hat(g)_i = g_i + sum_(j != i) g_j Delta_i Delta_j + O(c^2). $
Les signes annulent les termes croisés en moyenne. En l’absence de bruit instrumental, leur variance au premier ordre vaut $sum_(j != i) g_j^2$. Un très grand gradient sur une cellule peut donc masquer l’information sur toutes les autres.

== Une expérience à deux paramètres
Si $g=(3,1)$, les deux directions distinctes à un signe global près sont $(1,1)$ et $(1,-1)$. Elles produisent respectivement $(4,4)$ et $(2,-2)$. Leur moyenne redonne $(3,1)$. Dans la deuxième expérience, le signe individuel de la petite composante est faux.

#flow[État initial][Sonde +][Sonde −][Restauration][Écriture]
#cap[Fig. 4  —  Le protocole d’AmberLearning compte quatre commandes, dont deux seulement produisent des coûts.]
== Le coût caché des sondes
Pour $p$ cellules, les deux coûts peuvent exiger de déplacer $p$ conductances, puis de les rétablir. Une polarisation temporaire superposée à la mémoire réduit potentiellement l’usure. Elle modifie cependant le paramètre effectivement sondé. Il faut établir le gain entre cette commande et la conductance permanente.

Une amplitude trop faible conduit à des lectures identiques. Une amplitude excessive explore une courbure étrangère à la pente locale. Sur un réseau hétérogène, regrouper les paramètres par unité et par plage réduit le risque qu’un seul groupe domine la mesure. La calibration de gains ou de quelques constantes de temps constitue un premier usage raisonnable.

#chap[02   /   APPRENDRE][De la dérivée à la programmation]
Un memristor dont la conductance augmente de huit niveaux par impulsion et diminue de six niveaux ne suit pas une descente symétrique. Avec un budget de deux impulsions, une cellule initialisée au niveau 50 peut atteindre au plus 66 vers le haut et 38 vers le bas. Une consigne de 80 n’autorise donc pas à supposer que le modèle physique est au niveau 80.

== Trois nombres à conserver
#tab((1fr,1.9fr),[Valeur],[Usage],
[Consigne],[Ce que la règle d’apprentissage demande après projection sur les bornes.],
[Relecture],[Ce que le contrôleur peut constater avec sa résolution et son bruit.],
[État simulé],[Ce que le simulateur connaît pour évaluer la fidélité de la relecture.])
Une vérification peut réussir alors que la cellule a manqué la cible. Un comparateur de codes ne voit pas sous le pas de quantification. Avec du bruit, un code correct peut apparaître pendant une excursion aléatoire. Une seconde lecture indépendante coûte du temps mais aide à estimer ce risque.

```julia
using AmberLearning
network = HopfieldCrossbar(1, 1, 1)
n = length(network.conductances)
mask, gains = trues(n), ones(n)
requested = fill(80e-6, n)
writer = PulseWriter(up = 8, down = 6, budget = 2)
r = write_verify(writer, network, requested;
                 selected = mask, gains = gains)
programmed = r.network
nreads = sum(r.reads)
npulses = sum(r.pulses)
```
#cap[Extrait d’API. Les consignes sont en siemens. Le masque et les gains suivent l’ordre des cellules du réseau.]
== Le piège de la restauration
Une mise à jour SPSA peut échouer au milieu d’une séquence de commandes. Restaurer les niveaux précédents est alors une nouvelle opération physique, elle-même plafonnée et bruitée. Une expérience reproductible doit conserver l’état atteint après l’échec. Effacer l’échec en restaurant gratuitement la copie logicielle surestime la robustesse.

Pour une sonde quantifiée, employer la séparation relue plutôt que la séparation demandée. Si les deux niveaux se confondent, interrompre l’estimation. Avec des erreurs de lecture importantes, le rapport lui-même peut être biaisé.

#chap[03   /   ÉQUILIBRES][La profondeur par relaxation]
Un modèle à équilibre profond, ou DEQ [3], définit son état par une équation de point fixe. Pour l’électronicien, il est souvent plus simple d’écrire le bilan des courants sur les nœuds libres :
$ F(v,theta,u)=0. $
Un équilibre n’est exploitable que si le circuit l’atteint et si l’on sait quelle solution il choisit. Une simulation continue qui retourne une racine ne suffit pas à démontrer l’attractivité dynamique de cette racine.

== Différentier la solution
Supposons la jacobienne $J=partial F/partial v$ inversible au point atteint. À entrée fixe, une petite variation vérifie $J dif v + F_theta dif theta=0$. Pour une perte qui dépend des paramètres par l’état, introduisons un adjoint :
$ J^top lambda = nabla_v L, quad nabla_theta L = - F_theta^top lambda. $
Une résolution adjointe suffit pour une perte scalaire, même si les paramètres sont nombreux. Le coût d’extraire ou de stocker chaque composante subsiste. Si la perte dépend directement d’un paramètre, il faut ajouter sa dérivée explicite.

== Comment savoir que l’équilibre est atteint ?
Pour une relaxation $C dot(v)=-F$, suivre à la fois le résidu et la variation entre deux lectures. Une dérivée faible peut simplement traduire une grande capacité. Près d’une singularité, un petit résidu peut correspondre à un écart d’état important puisque $Delta v approx -J^(-1) F$.

Répéter le transitoire depuis un état déchargé puis depuis un état proche de la saturation aide à détecter une dépendance à l’initialisation. Des sorties égales ne garantissent pas que les nœuds cachés sont égaux. Comparer les gradients complète le contrôle.

#note[Temps physique et profondeur][Un point fixe partage les paramètres au cours de la relaxation. Sa profondeur de calcul apparente dépend du temps d’établissement et de la précision demandée. Une couche implicite ne garantit aucune latence déterminée à elle seule.]

#chap[03   /   ÉQUILIBRES][La réciprocité fournit l’adjoint]
Dans le réseau résistif étudié, une cellule entre deux nœuds apporte à $J$ une matrice $g b b^top$, où $b$ code l’orientation de la branche. Les éléments locaux ajoutent des termes diagonaux. Après élimination des tensions imposées, la jacobienne est symétrique. Des fuites strictement positives et des conductances différentielles positives assurent ici son inversibilité.

Prenons $L=norm(P v-y)^2/2$, où $P$ sélectionne les sorties. Un port ajoute au bilan $s G_0 P^top(P v-y)$. À commande nulle, la réponse $q=partial v/partial s$ vérifie
$ J q = -G_0 P^top (P v-y), quad q=-G_0 lambda. $
Le même réseau résout donc le problème adjoint. La dérivée selon le poids normalisé $g/G_0$ devient le produit de deux différences locales.

#note[La sonde fait déjà le produit][Pour une chute $d=v_i-v_j$, la dérivée de $d^2$ par rapport à $s$ vaut $2d(q_i-q_j)$. Un multiplicateur qui met sa propre entrée au carré produit le bon terme dans sa réponse incrémentale. Une entrée imposée a une réponse incrémentale nulle.]
== Deux façons d’interroger la cellule
La propagation à l’équilibre [4, 5] compare des régimes faiblement orientés vers la cible. En version centrée, on lit les carrés de chute aux commandes $+beta$ et $-beta$, puis on divise leur différence par $4beta$. Le biais de cette différence est d’ordre $beta^2$ sous hypothèse de régularité.

L’analyse petit signal linéarise directement les équations au point libre. Dans AmberLearning, l’horloge est multipliée par $beta$. La lecture du carré est donc divisée par $2beta$ pour une excitation unitaire. On retrouve le gradient continu au niveau programmé, sans différencier le mécanisme d’arrondi de la mémoire.

Cette identité dépend de la réciprocité du réseau réduit. Une source commandée dirigée peut briser la symétrie, même si les conductances ont deux bornes passives.

#chap[03   /   ÉQUILIBRES][Ce que mesure la sonde DEQ]
Le cas de contrôle comporte une entrée différentielle, deux populations cachées de deux neurones et deux sorties. Chaque cellule possède une sonde. La référence déplace sa conductance d’un niveau de chaque côté et rapporte la différence de perte à la variation du poids normalisé. Les seize composantes obtenues sont non nulles.

```julia
using AmberLearning
net = HopfieldCrossbar(1, (2, 2), 2;
    centered = true, beta = 0.02, probes = 1:16)
g = [180,25,30,120,110,30,20,70,
     90,40,35,75,120,25,30,95] .* 1e-6
net = program_memristors(net, g)
r = deq_gradient(net, [0.4], [0.14, -0.07])
```
#tab((1fr,1.6fr,1fr),[Fréquence],[Erreur relative en phase],[Lecture],
[0 Hz],[$3.99 times 10^(-7)$],[Statique],
[10 Hz],[$8.19 times 10^(-5)$],[Quasi statique],
[100 Hz],[$8.12 times 10^(-3)$],[Déphasage],
[1 kHz],[$0.504$],[Forte erreur])
#cap[Simulation Amber. Norme euclidienne de l’écart divisée par la norme de la référence. Le protocole complet figure dans AmberLearning/DEQ.fr.md.]
Le transitoire centré, avec des phases de 5 ms, donne une erreur relative de $2.02 times 10^(-4)$. Les deux méthodes ont des erreurs différentes. La première dépend de la validité de la linéarisation et de la résolution du solveur. La seconde dépend aussi du temps de relaxation et de l’amplitude des perturbations.

Une excitation de laboratoire aurait une amplitude finie. Il faudrait rejeter la composante continue, synchroniser la lecture, puis intégrer suffisamment longtemps pour réduire le bruit. La valeur à 0 Hz est une limite mathématique. Elle n’établit ni le rapport signal sur bruit ni le débit d’un démodulateur réel.

#chap[03   /   ÉQUILIBRES][Un crossbar, deux équilibres]
La formulation implicite d’El Ghaoui et ses coauteurs [6] suggère une autre architecture. Groupons les paramètres dans $M$. L’état caché est $x$, l’entrée $u$, la sortie $y$ et la préactivation $z$.
$ vec(z,y) = mat(A,B;C,D) vec(x,u), quad x=phi(z). $
La partie supérieure du crossbar est rebouclée à travers une activation. La partie inférieure lit la sortie. À l’équilibre, on conserve $x$, l’entrée et la pente locale de chaque activation. Posons $S=op("diag")(phi'(z))$ et $e=nabla_y L$.

#tag[PHASE AVANT  ·  NON LINÉAIRE]
#flow[$x,u$][$M$][$z,y$][$phi(z)$][Retour vers $x$]
#tag[PHASE ADJOINTE  ·  LINÉAIRE]
#flow[$delta,e$][$M^top$][$lambda,nabla_u L$][$S lambda$][Retour vers $delta$]
#cap[Fig. 5  —  Proposition de commutation. Les deux chaînes partagent les mêmes cellules. Les circuits de périphérie changent de fonction.]
La différentiation de la boucle donne $dif x=S(dif A x+A dif x+dif B u)$ à entrée fixe. En regroupant les termes qui multiplient $dif x$ dans la dérivée de la perte, on obtient
$ lambda=A^top S lambda+C^top e, quad delta=S lambda. $
Il suffit donc de fermer la seconde boucle sur $delta=S(A^top delta+C^top e)$. Le signal du bas vaut $B^top delta+D^top e$, ce qui autorise la composition avec un étage précédent.

#note[Ce que l’on gagne][La matrice récurrente peut être asymétrique. La transposition est réalisée par le sens de lecture. Les gains sont figés au point avant. Il devient possible d’augmenter l’excitation adjointe sans déplacer cet équilibre mémorisé.]
Le circuit complet de ces deux boucles reste à construire dans AmberLearning. Les commutateurs et circuits de maintien de l’adjoint séquentiel fournissent déjà une partie des composants.

#chap[03   /   ÉQUILIBRES][Pleine amplitude et limites de gain]
Une fois les deux phases stabilisées, les quatre gradients se ramènent à un produit extérieur :
$ nabla_M L=vec(delta,e) vec(x,u)^top
= mat(delta x^top,delta u^top;e x^top,e u^top). $
Les colonnes conservent les tensions de la phase avant. Les lignes portent l’erreur et les signaux adjoints. La géométrie du calcul coïncide avec celle de la mémoire. L’accès simultané à ces deux familles de signaux peut cependant exiger un routage supplémentaire.

== Pourquoi la mise à l’échelle fonctionne
Si les pentes sont constantes et les amplificateurs linéaires, remplacer $e$ par $k e$ multiplie $delta$ et le gradient par $k$. On peut donc choisir un gain adapté à la lecture puis diviser le résultat par ce gain. Une activation saturée dont la pente est nulle le reste. Un gain global ne rétablit pas une composante perdue.

Pour $phi(z)=tanh(z)$, la pente vaut $1-x^2$. Une mémoire analogique de $x$ et un carré suffisent. Pour une activation écrêtée à ±1, un bit indique si le neurone est dans la zone linéaire. Aux cassures, fixer une convention et mesurer la fréquence des changements de branche dus au bruit.

== Une propriété de stabilité à préserver
Avec une constante de temps commune, les matrices dynamiques locales, à un facteur positif près, sont $-I+S A$ et $-I+S A^top$. Les produits $S A^top$ et $A^top S$ ont le même polynôme caractéristique. Le second est la transposée de $S A$. Les deux relaxations partagent donc leurs valeurs propres dans ce modèle idéal.

Cela ne borne pas les pics transitoires. Une matrice non normale peut amplifier fortement une direction avant de la laisser décroître. Des TIA de bande passante finie ajoutent encore des états.

#note[Contrôle de transposition][Pour deux vecteurs aléatoires $a,b$, mesurer $b^top M a$ puis $a^top M_"retour" b$. Répéter à plusieurs amplitudes et plusieurs polarisations. Le défaut d’égalité révèle une transposition imparfaite, une saturation ou une dérive.]

#chap[04   /   SÉQUENCES][Une mémoire dans les composants]
Un modèle d’espace d’état linéaire décrit $dot(x)=A x+B u$ et $y=C x+D u$. Dans un réseau RC passif, l’équation nodale s’écrit plutôt $M dot(v)=-G v+B u$. Si les capacités sont indépendantes et positives, la matrice $-M^(-1)G$ est semblable à une matrice symétrique pour un réseau réciproque. Les pôles obtenus sont réels. Pour obtenir des modes oscillants, ajouter d’autres formes de stockage ou des couplages actifs.

== Une banque de mémoires exponentielles
Le cas diagonal inspiré des SSM [7] permet une réalisation particulièrement directe. Chaque branche reçoit la même entrée et obéit à $tau_i dot(x)_i=u-x_i$. La sortie est $z=sum_i w_i x_i$. Sur un palier constant de durée $h$, la solution exacte est
$ x_i(t+h)=u+(x_i(t)-u) exp(-h/tau_i). $
#plot(x=>1-2*calc.exp(-8*x),x=>1-2*calc.exp(-2*x),h:35mm)
#cap[Fig. 6  —  Échelon de −1 à +1. En vert, huit constantes de temps sur la fenêtre. En orange, deux. Les sorties finales diffèrent encore.]
Une différence entre un mode rapide et un mode lent détecte une transition. Si les poids somment à zéro, une entrée constante finit par disparaître de la sortie. Le même circuit constitue donc une mémoire et un détecteur de changements.

== Choisir les échelles
Pour couvrir plusieurs décades, espacer initialement les constantes de temps de manière géométrique. Une constante très courte devant le pas de lecture produit un signal presque identique à l’entrée. Une constante très longue devant l’essai reste proche de son état initial. Dans les deux cas, la mesure contient peu d’information sur sa valeur.

Avant une identification, exciter le réseau par des paliers de durées variées. Tenir certaines durées à l’écart de l’ajustement pour vérifier l’interpolation temporelle.

#chap[04   /   SÉQUENCES][Une réplique RC pour la dérivée]
Il est naturel d’ajuster $rho_i=ln(tau_i/tau_0)$ avec une durée de référence fixe. Un incrément de $rho_i$ représente une variation relative de la constante de temps. La dérivée $s_i=partial x_i/partial rho_i$ satisfait
$ tau_i dot(s)_i=x_i-u-s_i . $
Pour le voir, dériver le produit $tau_i dot(x)_i$. Le terme supplémentaire vaut $tau_i dot(x)_i=u-x_i$. Une seconde branche de même constante de temps, excitée par la différence $x_i-u$, porte donc la sensibilité.

#flow[Entrée $u$][Mode $x_i$][Différence $x_i-u$][Réplique $s_i$]
#flow[Erreur $z-y$][Produit par $w_i s_i$][Intégrateur][Gradient]
#cap[Fig. 7  —  La réplique est locale au mode. Le signal d’erreur est commun à toutes les branches.]
Sur un horizon $T$, prenons $L=integral_0^T (z-y)^2 dif t/(2T)$. Deux accumulateurs par mode suffisent :
$ partial L/partial w_i = 1/T integral_0^T (z-y)x_i dif t, quad
partial L/partial rho_i = 1/T integral_0^T (z-y)w_i s_i dif t . $
```julia
m = RCStateSpace([1e-3, 3e-3], [0.8, -0.2])
r = sequence_gradient(m, [0.2, -0.3, 0.1],
    [0.0, 0.1, -0.1], 1e-3; substeps = 400)
r.gradient.weights, r.gradient.logtau
```
La référence de test développe le carré d’une somme d’exponentielles et intègre chaque terme exactement sur chaque palier. Elle applique ensuite des différences centrées à cette perte. Les quatre dérivées simulées sont à moins de 1 % de cette référence.

Cette vérification suppose des répliques appariées. Si l’on change une résistance physique partagée entre plusieurs modes, la dérivée totale doit inclure tous ses effets. Les accumulateurs ont aussi une fuite de constante de temps $10^4$ s dans ce modèle.

#chap[04   /   SÉQUENCES][Une cellule liquide non linéaire]
Les Neural ODE [8] proposent un champ de dérivées paramétré. Les réseaux à constante de temps liquide [9] permettent de moduler la vitesse d’évolution. La cellule scalaire d’AmberLearning isole ces deux idées. En unités normalisées, avec une capacité et une tension d’inversion unitaires,
$ a=1/(1+exp(-u)), quad dot(v)=-ell v+w a(1-v)-kappa v^2 . $
La porte $a$ est précalculée dans Julia. Les produits impliquant l’état sont réalisés dans le circuit. À rétroaction nulle, la constante de temps vaut $1/(ell+w a)$. Quand la porte s’ouvre, la réponse accélère et la tension d’équilibre augmente.

== Calculer les sensibilités pendant la séquence
La dérivée du champ par rapport à l’état est $-h$, avec $h=ell+w a+2kappa v$. Trois répliques partagent cette même fuite instantanée :
$ dot(s)_ell=-h s_ell-v, quad dot(s)_w=-h s_w+a(1-v), $
$ dot(s)_kappa=-h s_kappa-v^2. $
Pour la perte intégrale $integral (v-y)^2 dif t$, les courants de gradient sont proportionnels à $2(v-y)s_p$. Cette normalisation diffère de la moyenne de la demi-erreur quadratique du SSM. Diviser par $2T$ permet de comparer les conventions.

```julia
c = LiquidCell(leak = 0.6, gain = 1.2, feedback = 0.8)
r = liquid_gradient(c, [1.0, -2.0, 0.5],
                    [0.2, 0.1, 0.4]; duration = 0.5)
r.gradient.feedback
```
Le test résout indépendamment l’équation quadratique d’Euler implicite et vérifie les dérivées à une tolérance absolue de $10^(-7)$ sur la même grille. Il vérifie aussi qu’inverser les entrées change l’état final.

#note[Passage à l’échelle][Pour un système dense de $n$ états et $p$ paramètres, les sensibilités directes occupent en général $n p$ états. La banque diagonale évite ce coût grâce à l’absence de couplages croisés.]

#chap[04   /   SÉQUENCES][Deux récurrences, deux mémoires]
Un réseau peut chercher un équilibre à chaque date tout en mémorisant le résultat de la date précédente. Pour une entrée $u_t$, considérons
$ x_t=phi(A x_t+B u_t+E x_(t-1)), quad y_t=C x_t. $
À chaque date, la matrice $A$ régit une relaxation interne. La matrice $E$ transporte l’histoire. Pour une somme de pertes, en posant $e_t=nabla_(y_t) L$, l’adjoint vérifie
$ delta_t=S_t(A^top delta_t+C^top e_t+E^top delta_(t+1)). $
L’ultime terme est nul après la dernière observation. La résolution locale par équilibre linéaire reste disponible, mais le signal futur oblige à remonter la séquence. Conserver les pentes et les états, rejouer les entrées ou tronquer la dépendance temporelle sont des choix distincts.

== Transport d’état dans Reactant
```julia
using AmberLearning
import Reactant
Reactant.set_default_backend("cpu")
m = RCStateSpace([1e-3, 3e-3], [0.8, -0.2])
x = Float32[0.2 -0.3 0.1; -0.5 0 0.1]
u, s = map(Reactant.to_rarray, (x, zeros(Float32, 2, 2)))
run = compile_sequence(m, 1e-3, u, s)
a = run(u, s)
b = run(u, a.state)
```
Ce code illustre le transport d’état sur le SSM diagonal. Les lignes sont des séquences indépendantes. Les colonnes suivent le temps. Le deuxième appel répète le même motif en conservant la mémoire. La forme de l’état est modes × séquences. Les constantes et les poids sont fixés lors de la compilation.

La propagation avant compilée sur CPU échantillonne les fins de palier. Pour comparer à une accumulation continue de perte, il faut aussi intégrer entre ces dates. Le test de découpage compare une séquence entière à deux fragments successifs.

#note[Cas limite][Si $E=0$, le gradient de chaque équilibre est indépendant des autres dates. Si $A=0$, on retrouve une récurrence temporelle explicite. Ces deux cas fournissent des tests avant d’assembler les deux boucles.]

#chap[05   /   KAN PHYSIQUES][La fonction habite la connexion]
Dans une couche dense classique, chaque connexion multiplie une entrée par un scalaire. Le neurone applique ensuite une fonction à la somme. Dans une couche de Kolmogorov–Arnold [10], une connexion peut réaliser une fonction univariée entraînable. Le nœud de sortie somme ses contributions.
$ y_i^("MLP")=sigma(sum_j w_(i j)x_j+b_i), quad
y_i^("KAN")=sum_j f_(i j)(x_j). $
Cette permutation change les composants utiles. Un dispositif dont le courant varie de façon non linéaire avec la commande peut constituer une fonction de connexion. Il faut néanmoins vérifier qu’elle est reproductible et que les autres entrées ne la déforment pas.

#flow[$x_1$][$f_(i 1)$][Courant 1][Somme au nœud $i$]
#flow[$x_2$][$f_(i 2)$][Courant 2][Même nœud $i$]
#cap[Fig. 8  —  Le calcul de chaque branche précède la sommation. Les deux courants doivent peu dépendre de la tension du nœud commun.]
== Une limite qui guide la conception
Une couche additive seule vérifie $partial^2 y_i/(partial x_1 partial x_2)=0$ pour des fonctions régulières. Elle ne représente donc pas exactement $x_1 x_2$ sur un domaine ouvert. Une couche supplémentaire change la situation. Former $p=x_1+x_2$ et $q=x_1-x_2$, puis employer
$ x_1 x_2 = ((p)^2-(q)^2)/4 . $
Deux carrés et une soustraction produisent l’interaction. Si les entrées sont dans $[-1,1]$, les sommes atteignent ±2. Diviser les deux signaux par deux avant les carrés permet d’éviter une excursion double et absorbe le facteur quatre.

#note[Ce que garantit le théorème][Le théorème de représentation motive la composition de fonctions univariées et d’additions. Il ne garantit ni une petite aire, ni des fonctions faciles à fabriquer, ni un apprentissage robuste avec quelques composants par arête.]

#chap[05   /   KAN PHYSIQUES][Trois voies déjà explorées]
Les B-splines du KAN initial fournissent une base locale dont on ajuste les coefficients. En électronique, reconstruire une grille de nœuds, sélectionner les intervalles et calculer des polynômes peut coûter davantage que l’opération recherchée. Une question plus directe est de savoir quelles courbes une cellule offre sous plusieurs polarisations.

== Cellules en cloche
Wen et ses coauteurs [12] associent un transistor à réponse de type gaussien et un memristor dans une cellule de mémoire. La forme de la caractéristique courant–tension sert de primitive. L’intérêt algorithmique d’une base gaussienne est aussi discuté dans FastKAN [11]. Une cloche mesurée peut être dissymétrique, avoir un plancher et changer de largeur avec son amplitude. Ces dépendances font partie du modèle à identifier.

== Dispositifs à plusieurs commandes
Escudero et ses coauteurs [13] étudient des dispositifs nanométriques en silicium à plusieurs bornes. Des tensions de commande façonnent la fonction réalisée. Plusieurs unités peuvent être assemblées pour enrichir une arête. Pour l’apprentissage, la difficulté passe de l’évaluation de la fonction à l’identification de sa réponse aux commandes. À nombre de broches fixé, certaines directions peuvent être presque redondantes.

== Filtres programmables
Vidamour et ses coauteurs [14] utilisent des filtres passe-bande sur des réseaux analogiques programmables. Ils rapportent un bénéfice dépendant de la tâche, particulièrement pour des cibles continues lisses. Une réponse fréquentielle devient une fonction d’une entrée scalaire si un codeur transforme cette entrée en fréquence et qu’un détecteur mesure l’amplitude. Le temps d’établissement et le détecteur doivent alors figurer dans le bilan.

#tab((1fr,1fr,1.3fr),[Famille],[Commande utile],[Risque à mesurer],
[Cloche],[Centre et hauteur],[Couplage largeur–gain],
[Dispositif multiport],[Polarisations],[Dérive du profil appris],
[Passe-bande],[Fréquence et qualité],[Mémoire du symbole précédent])
#cap[Les deux dernières références sont des prépublications. Les trois architectures ne constituent pas une comparaison technologique à conditions égales.]

#chap[05   /   KAN PHYSIQUES][Composer des courbes réalisables]
Une première bibliothèque pourrait exposer des fonctions de courant mesurables. Pour une amplitude signée $a$, un centre $c$ et une largeur $s>0$, posons $z=(x-c)/s$. Une branche saturante fournit $a tanh(z)$. La différence de deux branches décalées produit une fenêtre lisse.
$ f(x)=a/2 (tanh((x-c+d)/s)-tanh((x-c-d)/s)). $
#plot(x=>th(9*(x - 0.5)),x=>(th(9*(x - 0.33))-th(9*(x - 0.67)))/2,h:36mm)
#cap[Fig. 9  —  Sur l’intervalle normalisé de 0 à 1, branche saturante en vert et fenêtre obtenue par différence en orange. La hauteur dépend aussi de la séparation.]
Pour une paire différentielle bipolaire idéale et appariée, le rapport des courants suit une exponentielle de la tension différentielle divisée par la tension thermique. À courant de queue fixé, leur différence suit donc une tangente hyperbolique. La largeur varie avec la température et avec une éventuelle dégénérescence d’émetteur. Le coefficient négatif peut être obtenu en inversant les sorties différentielles.

== Fabriquer une bosse avec la pente
La dérivée normalisée d’une branche saturante est $1-tanh^2(z)$. Elle donne une cloche qui décroît de façon exponentielle dans les ailes. Elle peut être obtenue par un carré et une soustraction, ou approchée par une fenêtre étroite après normalisation. Réduire la séparation réduit aussi l’amplitude différentielle. Une erreur de décalage entre les deux branches devient alors visible.

#note[Choix de prototype][Commencer avec des centres fixes, une largeur commune et des amplitudes signées programmables. Rendre les centres mobiles seulement si les résidus montrent une structure locale persistante. Cette progression permet de mesurer le gain apporté par chaque commande physique.]

#chap[05   /   KAN PHYSIQUES][Partager les fonctions d’entrée]
Dans une couche de $n$ entrées et $m$ sorties, dédier $K$ primitives non linéaires à chaque connexion requiert $m n K$ primitives. Si leurs centres et largeurs peuvent être partagés par les sorties, on peut d’abord calculer un dictionnaire de réponses pour chaque entrée.
$ b_(j k)=psi_(j k)(x_j), quad y_i=sum_(j,k) W_(i,j k) b_(j k). $
#flow[$n$ entrées][$n K$ réponses][Crossbar $m times n K$][$m$ sorties]
#cap[Fig. 10  —  Proposition pour AmberLearning. Les coefficients changent d’une arête à l’autre. Les formes élémentaires sont communes aux sorties.]
Pour 32 entrées, 64 sorties et 5 formes, la réalisation indépendante requiert 10 240 générateurs de fonctions. La factorisation en demande 160. Elle conserve cependant 10 240 coefficients, soit 20 480 conductances en codage différentiel. Les amplificateurs de distribution de chaque réponse doivent supporter la charge de 64 sorties.

== Ce que l’on perd en partageant
Une sortie peut avoir besoin d’une transition vers −0,8 et une autre vers 0,1. Si le dictionnaire ne couvre pas ces deux régions, les coefficients doivent compenser par de grandes combinaisons de signes opposés. La consommation et la sensibilité aux erreurs peuvent augmenter. Des groupes de sorties partageant leurs centres offrent un compromis intermédiaire.

== Quand la fonction change avec la charge
Si une branche réelle fournit $i_(i j)=f_(i j)(x_j)-g_(o,i j) u_i$, le courant de sortie dépend du potentiel de collecte. Un nœud flottant avec charge $G_L$ impose
$ u_i=frac(sum_j f_(i j)(x_j),G_L+sum_j g_(o,i j)). $
Si les conductances de sortie dépendent des entrées, une interaction implicite apparaît au dénominateur. Elle peut être utile, mais la couche additive choisie pour l’apprentissage n’en rend plus compte. Mesurer chaque branche à plusieurs tensions de collecte avant de choisir sa représentation.

#chap[05   /   KAN PHYSIQUES][Les gradients d’une arête]
Soit $f=a tanh(z)$, avec $z=(x-c) exp(-rho)$ en unités normalisées. La largeur est $s=exp(rho)$. Mémorisons $b=tanh(z)$ puis formons $d=a(1-b^2)$. Les quatre dérivées utiles sont
$ partial f/partial a=b, quad partial f/partial c=-d/s, quad
partial f/partial rho=-d z, quad partial f/partial x=d/s . $
L’erreur incidente $e_i$ multiplie chacune des trois premières grandeurs. La dernière, pondérée par $e_i$, s’ajoute aux contributions des autres sorties pour propager le gradient vers l’entrée.

== Réutiliser la matrice en sens inverse
Avec les fonctions partagées de la page précédente, le crossbar fournit $r=W^top e$. Chaque générateur de base reçoit une seule valeur $r_(j k)$, déjà sommée sur les sorties. Le signal à transmettre à la couche précédente est
$ bar(x)_j=sum_k r_(j k) psi'_(j k)(x_j). $
Un centre partagé reçoit de même $r_(j k) partial psi_(j k)/partial c_(j k)$. La dérivée du coefficient du crossbar vaut $e_i b_(j k)$. Les mêmes réponses mémorisées servent donc à former les produits extérieurs et à calculer les pentes.

#flow[Erreur $e$][$W^top$][$r_(j k)$][Pentes locales][Somme par entrée]
#cap[Fig. 11  —  Phase proposée pour une couche à dictionnaire partagé. Les pentes sont évaluées au point avant et maintenues pendant la lecture.]
== Dériver la commande réelle
Un courant de polarisation peut déplacer simultanément l’amplitude, le centre et la largeur. Pour une commande physique $p$, le gradient est alors la somme des trois dérivées partielles multipliées par $dif a/dif p$, $dif c/dif p$ et $dif rho/dif p$. Prendre seulement le terme de gain peut inverser la direction utile.

Le banc Julia joint vérifie les quatre dérivées idéales par différences centrées sur un point. L’écart absolu maximal est inférieur à $7 times 10^(-11)$. Ce test vérifie l’algèbre. Les multiplicateurs, la rétention des pentes et la loi de commande restent à valider électriquement.

#chap[05   /   KAN PHYSIQUES][Banc numérique de fonctions]
Pour isoler l’effet du choix de base, considérons une seule arête sur $[-1,1]$. La cible combine une oscillation et une tendance quadratique :
$ f(x)=0.45 sin(1.4 pi x)+0.32 x^2-0.15x . $
L’apprentissage utilise 65 points régulièrement espacés, extrémités comprises. Les 64 milieux d’intervalles servent uniquement à l’évaluation. La référence affine obtient une racine d’erreur quadratique moyenne de 0,3216. Les autres modèles ajoutent trois, cinq ou neuf réponses élémentaires à la constante et au terme linéaire.

#plot(x=>{let u=2*x - 1; .45*calc.sin(1.4*calc.pi*u)+.32*u*u - 0.15*u},x=>calc.exp(-calc.pow((2*x - 1)/.32,2)),h:32mm)
#cap[Fig. 12  —  Cible en vert et exemple de base en cloche en orange. Abscisse de −1 à 1. La cloche seule ne constitue pas un ajustement.]
Les centres couvrent uniformément $[-0.9,0.9]$. La largeur nominale est 0,32. Les colonnes non linéaires de la matrice $H$ valent $tanh(z)$ ou $exp(-z^2)$. Pour les deux familles, les coefficients minimisent
$ norm(H w-f)^2+10^(-5) norm(w)^2 . $
La pénalisation s’applique aussi aux deux colonnes affines. Les mêmes entrées sont utilisées pour les deux familles. Le banc n’ajuste ni la largeur ni les centres.

== Une dérive volontairement simple
Appliquons ensuite un déplacement commun de +0,04 à tous les centres et une augmentation de largeur de 10 %. D’abord, les poids restent inchangés. Ensuite, on les réidentifie avec les 65 mêmes points et les bases effectivement obtenues. Il s’agit d’un défaut systématique construit, sans tirage aléatoire ni bruit de lecture.

#note[Reproduction][Depuis le dossier du document, exécuter `julia banc.jl`. Le script utilise uniquement LinearAlgebra et Printf. Il imprime les trois erreurs et la somme des amplitudes absolues des branches non linéaires au point nominal.]

#chap[05   /   KAN PHYSIQUES][Pourquoi cinq branches déçoivent]
Les valeurs ci-dessous sont les racines des erreurs quadratiques moyennes, sur les mêmes 64 points intermédiaires. La dernière colonne donne la somme des modules des coefficients non linéaires nominaux.
#tab((1.15fr,.5fr,1fr,1fr,1fr,.9fr),[Base],[$K$],[Nominal],[Après dérive],[Réajusté],[$sum abs(a_k)$],
[tanh],[3],[0,03263],[0,07753],[0,03293],[1,77],
[tanh],[5],[0,01752],[0,46328],[0,01128],[14,09],
[tanh],[9],[0,00088],[0,11001],[0,00085],[3,39],
[Cloche],[3],[0,09815],[0,17548],[0,14365],[3,31],
[Cloche],[5],[0,04390],[0,08206],[0,02953],[2,34],
[Cloche],[9],[0,00085],[0,07067],[0,00069],[2,09])
#cap[Tableau 1  —  Résultats de banc.jl. La colonne « Après dérive » conserve les anciens poids.]
== Une explication à tester
Passer de trois à cinq tangentes réduit l’erreur nominale. Après dérive, le modèle à cinq branches devient moins précis que la droite de référence. Ses grandes amplitudes suggèrent des compensations entre branches. En effet, si chaque réponse de base change d’au plus $epsilon$, alors
$ abs(Delta y) lt.eq epsilon sum_k abs(a_k). $
Cette borne est pessimiste. Elle explique pourquoi surveiller la somme des amplitudes, sans prouver que celle-ci est seule responsable du classement. Une dérive commune corrèle les erreurs. On pourrait comparer une pénalité plus forte, une borne explicite sur le courant ou un autre placement des centres.

== Pourquoi la calibration est instructive
Réajuster seulement les coefficients ramène l’erreur du cas à cinq tangentes à 0,01128. La base déplacée est ici plus adaptée à la cible après réajustement. Avec trois cloches, une erreur importante subsiste. Les deux situations appellent des décisions différentes, recalibrer les amplitudes ou modifier les fonctions accessibles.

Une seule cible lisse ne départage ni KAN et MLP ni les technologies de fabrication. Elle suffit à réfuter l’idée que l’ajout de branches améliore nécessairement la robustesse d’une arête.

#chap[06   /   AUTRES DYNAMIQUES][Qu’apprend un réservoir physique ?]
Avant d’installer une mémoire de gradient dans chaque cellule, on peut mesurer ce que le système calcule spontanément. Le calcul par réservoir [15] fixe une dynamique, puis ajuste une lecture à partir de ses états. Un réseau de filtres, une ligne à retard suivie d’une non-linéarité ou une grille de composants dispersés peut servir de réservoir.

Soit $X$ la matrice dont chaque ligne contient les observations disponibles à une date. Pour des cibles $Y$ et une régularisation positive $alpha$, les coefficients de lecture vérifient
$ (X^top X+alpha I) W=X^top Y . $
Une résolution par factorisation évite de former l’inverse. Le nombre de colonnes ne mesure pas à lui seul la richesse du réservoir. Cent tensions presque identiques ne donnent guère plus d’information qu’une seule. Examiner les valeurs singulières de la matrice centrée aide à repérer ce cas.

== Séparer mémoire et non-linéarité
Présenter des bits indépendants codés ±1. Pour une première tâche, récupérer le bit reçu $d$ instants auparavant. Pour une seconde tâche, récupérer le produit du bit présent et de ce bit ancien. Un réservoir linéaire suivi d’une lecture linéaire peut conserver le passé. Sur cette distribution équilibrée, chaque terme linéaire est décorrélé du produit pour $d>0$. La seconde tâche exige une interaction.

#flow[Bits][Réservoir fixe][Prises de tension][Lecture entraînée]
#cap[Fig. 13  —  Garder les mêmes prises et les mêmes entrées pour les deux tâches. Seuls les coefficients de lecture changent.]
Une arête KAN en sortie peut fournir cette interaction si elle reçoit déjà un mélange des deux dates. Un carré appliqué à leur somme contient le terme croisé. Des fonctions univariées appliquées séparément aux deux bits avant une simple addition échoueraient pour la même raison que la couche additive isolée.

#note[Contrôle expérimental][Séparer les séquences d’entraînement et de test avant de former les fenêtres. Laisser s’éteindre le transitoire initial. Évaluer plusieurs délais et comparer à une ligne à retard de même nombre de prises.]

#chap[06   /   AUTRES DYNAMIQUES][Lire une phase sans horloge absolue]
Un oscillateur en quadrature fournit deux tensions $x_i=A_i cos(phi_i)$ et $y_i=A_i sin(phi_i)$. Considérons deux oscillateurs de même fréquence. Deux multiplicateurs et une addition donnent
$ x_i x_j+y_i y_j=A_i A_j cos(phi_i-phi_j). $
Une rotation commune des phases ne change rien au résultat. Le second produit annule la composante à fréquence double du premier lorsque les quadratures sont idéales. La lecture peut donc être instantanée, à la bande passante des multiplicateurs près.

#plot(x=>calc.cos(4*calc.pi*x),x=>calc.cos(4*calc.pi*x + calc.pi/3),h:35mm)
#cap[Fig. 14  —  Deux oscillations d’amplitude unité espacées de 60°. Avec leurs quadratures, le produit scalaire vaut 0,5 à tout instant.]
== Ce que la lecture ne sait pas distinguer
Deux oscillateurs en phase dont les amplitudes valent 1 et 0,5 donnent eux aussi 0,5. Si l’amplitude varie avec le couplage, entraîner la lecture brute peut conduire à exploiter une variation d’amplitude plutôt que la phase. La normalisation par les deux modules élimine cette ambiguïté en régime établi, au prix d’un calcul supplémentaire et d’une mauvaise condition au voisinage de zéro.

Le cosinus est pair. Pour distinguer avance et retard, former aussi $y_i x_j-x_i y_j$. Cette composante signée fournit le sinus de l’écart, multiplié par les amplitudes. L’ensemble des deux lectures représente une différence de phase sans discontinuité de branche à ±π.

== Expérience proposée
Dans AmberLearning, combiner deux blocs `QuadratureOscillator`, un `ReciprocalCoupler` et une lecture `PhaseReadout`. Faire varier la fréquence propre du second oscillateur, puis répéter en modifiant le couplage. Relever le temps de verrouillage, la dérive résiduelle de phase et les modules. Une phase stable sur une fenêtre trop courte peut cacher un battement lent.

#chap[07   /   SYNTHÈSE][Un KAN implicite à bases partagées]
Les deux pistes les plus prometteuses se rejoignent dans une architecture que l’on peut soumettre à un test précis. Au lieu de reboucler directement un vecteur d’activations scalaires, développer chaque tension d’état dans une petite banque de fonctions. Notons $b(x)$ la concaténation de ces réponses et $H=partial b/partial x$ leur jacobienne au point libre.
$ x=W b(x)+B u, quad y=C x . $
Chaque colonne de $H$ n’a de composantes non nulles que dans la banque de l’entrée correspondante. Un seul étage implicite peut donc combiner plusieurs formes par connexion et des interactions par rétroaction.

== Un adjoint qui tient dans les mêmes blocs
Pour une perte de sortie, l’équation adjointe devient
$ lambda=H^top W^top lambda+C^top e. $
Le crossbar en sens inverse calcule $W^top lambda$. Les pentes mémorisées multiplient ces composantes, puis chaque banque les somme. Les gradients sont $lambda b(x)^top$ pour $W$ et $lambda u^top$ pour $B$. Une commande $p$ de la banque reçoit $(W^top lambda)^top partial b/partial p$.

#flow[Équilibre][Maintien des bases][Lecture inverse][Pentes][Retour]
#cap[Fig. 15  —  Architecture proposée. Le coût des fonctions se paie à l’entrée du crossbar et dans les pentes mémorisées.]
== Un test avant toute fabrication
Commencer avec deux états et trois fonctions par état. Choisir des poids assez faibles pour que la norme de $W H$ reste inférieure à un sur le domaine exploré. Une borne uniforme sur un domaine convexe invariant suffit à assurer la contraction. Une estimation en quelques points ne la garantit pas.

Comparer la solution adjointe à des différences finies sur les amplitudes, puis déplacer un seul centre partagé. Injecter une erreur de maintien sur une pente et mesurer le premier défaut de direction. Lorsque la boucle approche d’un gain unité, la sensibilité aux erreurs devient elle-même un résultat de conception.

#note[Statut][Il s’agit d’une proposition dérivée des équations précédentes. Le banc univarié valide les fonctions élémentaires. Il ne valide pas cette boucle implicite complète.]

#chap[07   /   SYNTHÈSE][Du modèle Lux à la sonde Amber]
Le logiciel doit permettre de changer de niveau de détail sans perdre l’identité du paramètre observé. Lux décrit les couches et l’état. Le modèle réduit fournit une propagation par lots et des références différentiables avec Enzyme. Amber décrit le réseau chargé. Reactant compile les calculs réguliers dont les dimensions sont connues.

```julia
using AmberLearning, Random
import Lux
model = Lux.Chain(; hidden = Lux.Dense(2 => 2, tanh),
                    readout = Lux.Dense(2 => 1))
ps, st = Lux.setup(Xoshiro(41), model)
block, p = realize(model, ps; floor = 1f-6)
c = generate_adjoint(block, p, [0.2, -0.3]; target = [0.1])
info = layer_info(c, "model.hidden")
cell = info.devices.gplus[1, 2]
origin = device_origin(c, cell)
trial = simulate_adjoint(c)
signals = observe_layer(c, trial, "model.hidden")
grad = layer_parameters(c, trial.gradient, "model.hidden")
```
#cap[Extrait pour l’environnement AmberLearning/examples. Ici le modèle est une chaîne dense explicite. La traduction automatique du KAN implicite reste à développer.]
Le chemin logique mène aux deux banques de conductances. Dans l’autre sens, le nom du composant révèle la couche, le signe et la position. La mesure des tensions de colonne permet de distinguer une erreur de commande d’une saturation de lecture. L’audit lie le manifeste au schéma qui a produit la trace.

== Un contrat pour les prochaines fonctions
Pour une nouvelle arête, fournir sa caractéristique statique et son domaine, les bornes des commandes, l’impédance de sortie et le temps de stabilisation. Décrire séparément la fonction de pente et les valeurs à maintenir. Une primitive sans pente électrique peut rester utile si une calibration par perturbations est possible.

Le test essentiel relie les niveaux. Sur les mêmes entrées, comparer la sortie du modèle réduit, le signal électrique en charge et la direction du gradient. Ajouter ensuite une seule non-idéalité par essai pour rendre les écarts attribuables.

#chap[07   /   SYNTHÈSE][Décider du prochain prototype]
Trois expériences permettent de hiérarchiser les incertitudes sans construire immédiatement un grand réseau. Chacune comporte une référence, une perturbation contrôlée et une décision possible.

== A. Caractériser une arête et sa pente
Balayer l’entrée dans les deux sens à plusieurs vitesses. Répéter pour deux tensions de charge et trois polarisations. Si les courbes aller et retour diffèrent à vitesse faible, une base statique unique devient douteuse. Si elles coïncident, réserver une partie du balayage pour tester la pente obtenue par modulation. Comparer les erreurs après calibration à celles d’une simple branche affine.

== B. Fermer une boucle asymétrique
Réaliser un modèle implicite de deux états. Avant de fermer la boucle, vérifier la transposition par les produits bilinéaires. Puis enregistrer les pics lors du passage en mode adjoint. Faire varier le gain d’erreur sur une décade. Un gradient ramené à l’échelle qui dépend encore du gain indique une non-linéarité, une saturation ou une erreur de maintien.

== C. Tester une mémoire sur des séquences
Présenter des suites d’impulsions à aire identique et ordre différent. Réserver des intervalles et des dispositifs pour l’évaluation. Comparer une lecture instantanée, une banque RC et une cellule liquide. Répéter avec des constantes de temps légèrement différentes entre répliques et cellules principales. Cela mesure directement le prix de l’appariement.

#tab((1fr,1.7fr),[Bilan à publier],[Données minimales],
[Apprentissage],[Perte réservée, dispersion, alignement des gradients],
[Circuit],[Pics, charge, temps de stabilisation, taux d’échec],
[Exploitation],[Lectures, impulsions, réinitialisations et conversions],
[Énergie],[Intégrale des puissances sur les alimentations modélisées])
#note[Décision proposée][Commencer par la banque de fonctions partagée avec une lecture transposée. Ce seul montage éprouve la qualité des bases, la redistribution de l’erreur et la faisabilité du futur KAN implicite. Ne conclure sur l’énergie qu’après instrumentation des périphériques.]

#chap[08   /   SOURCES][Lectures et reproductibilité]
#let ref(n,url,title,details) = block(above:5pt,below:5pt,[
 #set par(justify:false,leading:.35em)
 #set text(size:11pt)
 #grid(columns:(9mm,1fr),text(fill:rust,weight:"bold",n),[#link(url)[#strong(title)] #details])
])
#ref("01","https://www.nature.com/articles/s41586-021-04223-6",[Wright et al. — Deep physical neural networks trained with backpropagation.],[Nature, 2022. Propagation physique et modèle de gradient.])
#ref("02","https://www.jhuapl.edu/spsa/pdf-spsa/spall_an_overview.pdf",[Spall — An Overview of the Simultaneous Perturbation Method for Efficient Optimization.],[Johns Hopkins APL Technical Digest, 1998.])
#ref("03","https://arxiv.org/abs/1909.01377",[Bai, Kolter et Koltun — Deep Equilibrium Models.],[NeurIPS, 2019. Différentiation du point fixe.])
#ref("04","https://arxiv.org/abs/1602.05179",[Scellier et Bengio — Equilibrium Propagation.],[Frontiers in Computational Neuroscience, 2017. Apprentissage par phases.])
#ref("05","https://arxiv.org/abs/2006.01981",[Kendall et al. — Training End-to-End Analog Neural Networks with Equilibrium Propagation.],[Prépublication, 2020. Circuits résistifs.])
#ref("06","https://arxiv.org/abs/1908.06315",[El Ghaoui et al. — Implicit Deep Learning.],[SIAM Journal on Mathematics of Data Science, 2021. Voir aussi l’annexe G du manuscrit.])
#ref("07","https://arxiv.org/abs/2206.11893",[Gu et al. — On the Parameterization and Initialization of Diagonal State Space Models.],[NeurIPS, 2022.])
#ref("08","https://arxiv.org/abs/1806.07366",[Chen et al. — Neural Ordinary Differential Equations.],[NeurIPS, 2018. Champs de dérivées paramétrés.])
#ref("09","https://arxiv.org/abs/2006.04439",[Hasani et al. — Liquid Time-constant Networks.],[AAAI, 2021. Dynamiques à constantes de temps variables.])
#ref("10","https://arxiv.org/abs/2404.19756",[Liu et al. — KAN: Kolmogorov-Arnold Networks.],[2024. Fonctions entraînables sur les arêtes.])
#ref("11","https://arxiv.org/abs/2405.06721",[Li — Kolmogorov-Arnold Networks are Radial Basis Function Networks.],[2024. Approximation des bases par des gaussiennes.])
#ref("12","https://www.nature.com/articles/s41467-026-69592-w",[Wen et al. — Computing-in-memory architecture for Kolmogorov-Arnold networks based on tunable Gaussian-like memory cells.],[Nature Communications, 2026.])
#ref("13","https://arxiv.org/abs/2602.07518",[Escudero et al. — Physical Analogue Kolmogorov-Arnold Networks based on Reconfigurable Nonlinear-Processing Units.],[Prépublication, 2026.])
#ref("14","https://arxiv.org/abs/2606.23742",[Vidamour et al. — Low-power analogue neural networks with trainable nonlinear connections for continuous control.],[Prépublication, 2026.])
#ref("15","https://www.nature.com/articles/s41928-024-01133-z",[Physical reservoir computing with emerging electronics.],[Nature Electronics, 2024. Revue des réservoirs physiques.])
#cap[Sources locales  ·  AmberLearning/DEQ.fr.md, Liquid.fr.md, Sequences.fr.md et tests associés. Depuis docs/analogique, compiler avec typst compile analogique.typ et exécuter julia banc.jl. Les titres en vert sont des liens.]
