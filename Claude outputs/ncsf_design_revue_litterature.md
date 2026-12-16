# Fréquences spatiales et contrastes pour le protocole nCSF chez des patients (SEP, MOGAD)

## Réponse courte

- **Fréquences spatiales : 6**, espacées régulièrement en log d'un facteur 2,5 environ : **0,08 – 0,2 – 0,5 – 1,25 – 3,2 – 8 c/deg**. On abandonne 16 c/deg et on garde une SF très basse pour le côté gauche de la courbe. Si on veut pouvoir détecter une perte localisée aux SF moyennes (possible dans la SEP), on peut passer à 7 SF.
- **Contrastes : 12 niveaux** espacés régulièrement en log d'un facteur 1,6 environ, de **0,5 à 100 %** : 0,5 – 0,8 – 1,3 – 2,1 – 3,4 – 5,5 – 9 – 14 – 23 – 38 – 61 – 100 %. On garde le même nombre qu'aujourd'hui, mais la gamme est décalée vers le haut, là où tomberont les seuils des patients. Ces niveaux ne sont réalisables que si l'écran affiche plus de 8 bits.
- **Variante plus efficace :** une plage de contraste propre à chaque SF, comme Roelofzen, réglée sur une CSF de contrôles. La plage descendrait d'un facteur 2 sous les seuils des contrôles et monterait jusqu'à 100 % pour toutes les SF.

Aucune étude publiée ne détermine le nombre optimal de SF ou de contrastes pour un fit nCSF. Ces choix reposent sur les designs qui ont marché, sur ce qu'on sait de la perte de sensibilité dans la SEP, et sur les deux pilotes. Ils sont à valider par simulation avant de scanner.

## Ce qui a été fait en IRM

### CSF neuronale : deux méthodes publiées en 2025

L'étude de référence pour notre approche est [Roelofzen 2025](https://doi.org/10.1162/imag_a_00469). Ils mesurent l'IRM à 7 T chez 5 sujets avec 6 SF (0,5, 1, 3, 6, 12 et 18 c/deg) et 12 contrastes par bloc, entre 0,25 et 80 % de Michelson. La plage de contraste dépend de la SF, les valeurs exactes sont en supplément. Les blocs durent 18 s, avec un contraste qui monte ou qui descend, et chaque sujet fait 10 à 12 runs de 5 min 21 s. Les auteurs ne rapportent ni fiabilité test-retest ni analyse du nombre de runs nécessaires. Leurs simulations montrent que le SFp et l'aire sous la courbe normalisée sont plus stables que le CSp. Ils notent que le modèle à 3 paramètres peut manquer des pertes sélectives, en citant une perte aux SF moyennes dans la SEP, et qu'un changement de contraste plus lent donne probablement de meilleures courbes de réponse au contraste.

[Goulet & Farivar 2025](https://doi.org/10.1152/jn.00463.2024), la méthode neuroCSF, procèdent autrement. Ils utilisent des balayages continus qui vont de 0,033 à 26 c/deg en passant de sous le seuil à au-dessus, avec des contrastes de 10 à 60 %, à 3 T chez 8 sujets. Le sujet appuie quand il perçoit le stimulus, sans consigne de fixation. Trois runs différents sont chacun répétés une fois, pour une session d'environ 30 minutes. La fiabilité devient acceptable (ICC > 0,5) seulement avec une ou deux paires de runs identiques : un run seul ne suffit pas. Le pic de SF en V1 fovéal est d'environ 1,9 c/deg. Les auteurs visent explicitement des cliniques comme la SEP.

### Accord de SF et courbe de réponse au contraste (labo de Sam Ling)

Pour l'accord en SF, [Aghajari 2020](https://doi.org/10.1152/jn.00291.2019) montre qu'un fit sur modèle n'a pas besoin de répéter chaque condition. Ils balaient 40 SF régulièrement espacées en log entre 0,5 et 12 c/deg, chacune vue 6 fois par run, à 90 % de contraste, et fittent un accord log-gaussien par voxel. Le pic de SF en V1 au centre vaut environ 2 c/deg et diminue avec l'excentricité. Le coût est élevé : 14 runs en 2 heures.

Pour la courbe de réponse au contraste, [Vinke 2022](https://doi.org/10.1523/JNEUROSCI.0106-21.2021) montre que l'état d'adaptation détermine sa forme. Avec 9 contrastes entre 2,7 et 96 %, une adaptation initiale à 16 % et des rappels de cette adaptation entre les stimuli, la courbe sature (modèle de Naka-Rushton). Sans contrôle de l'adaptation, elle devient presque linéaire. Ils expliquent les courbes linéaires des études antérieures par les designs en blocs, où l'état d'adaptation change. C'est directement pertinent pour nos rampes de contraste en blocs.

La suite, [Vinke 2026](https://doi.org/10.1167/jov.26.9.7), fitte la courbe de réponse au contraste directement sur le décours temporel. Une séquence aléatoire de 49 contrastes entre 4 et 100 %, plus des blancs, suffit en runs de 5 minutes, avec des tirages concentrés autour du contraste d'adaptation (16 %). Le maximum de réponse est bien estimé, mais c50 et l'exposant, qui fixent la partie montante de la courbe, sont moins stables.

Ensemble, ces études justifient d'échantillonner beaucoup de niveaux avec peu de répétitions, puisque le fit se fait sur tout le décours temporel. Elles signalent aussi que les rampes en blocs mélangent la réponse au contraste et l'adaptation.

### Vers la clinique

[Chow-Wing-Bom 2026](https://doi.org/10.7554/eLife.105930) montre qu'un protocole court et grossier suffit pour voir une perte de sensibilité corticale. Ils n'utilisent que 2 SF (0,3 et 3 c/deg) et 4 contrastes (7,5, 42, 60 et 100 %), en blocs de 13 s, avec 3 runs et une tâche minimale. Leur mesure est la pente de la réponse en fonction du contraste par position du champ visuel. Ils détectent un scotome simulé et une perte réelle chez un patient atteint de neuropathie optique de Leber, et les cartes sont reproductibles d'une session à l'autre. Ce design ne permet pas d'estimer une CSF : il mesure seulement une sensibilité globale.

## Ce qu'on attend chez les patients

### Sclérose en plaques

La perte de sensibilité au contraste est fréquente dans la SEP, même avec une acuité normale, et elle se mesure bien sur toute la courbe. Avec la méthode adaptative qCSF, l'aire sous la courbe log des patients sans antécédent de névrite optique est de 1,21, contre 1,42 chez des contrôles du même âge. Cela fait environ 0,2 log de perte moyenne, mesurée entre 1,5 et 18 c/deg. Le plus grand écart est du côté des basses SF et des bas contrastes, c'est-à-dire pour les grandes lettres peu contrastées. La reproductibilité est bonne en 25 essais, soit environ 3 minutes par œil ([Rosenkranz 2021](https://doi.org/10.3389/fnins.2021.591302)). La qCSF est aussi mieux liée à la qualité de vision rapportée par les patients que les échelles d'acuité à bas contraste ([Stellmann 2015](https://doi.org/10.1177/2055217315596184) (not read in full)).

La perte n'est pas la même à toutes les SF. Avec des réseaux de 1,5 à 20 c/deg, [Nunes 2014](https://doi.org/10.4103/0301-4738.116485) trouve, chez des patients rémittents (EDSS ≤ 5), des pertes surtout aux SF hautes en début de maladie, qui s'étendent aux SF basses et moyennes quand le handicap augmente. Le pic recule de 6 à 3 c/deg. D'autres études trouvent une perte de 0,5 à 2,5 c/deg sans névrite optique ([Vieira-Gutemberg 2014](https://doi.org/10.1017/S0952523814000182) (not read in full)), ou une perte à 6 et 18 c/deg, aggravée à 3 c/deg après une névrite ([Behnia 2025](https://doi.org/10.18240/ijo.2025.10.15) (not read in full)).

Le profil exact varie donc selon le stade et l'atteinte du nerf optique. Les patients peuvent perdre aux deux extrémités de la courbe, et parfois au milieu.

### MOGAD

Les données de sensibilité au contraste y sont presque absentes. Une revue de 35 études n'en trouve qu'une seule qui mesure la sensibilité au contraste. Le constat principal est que l'acuité récupère bien alors que l'atrophie axonale reste sévère, et que l'acuité à bas contraste et le champ visuel restent anormaux même quand l'acuité est normale ([Chan 2025](https://doi.org/10.1016/j.jneuroim.2025.578715) (not read in full)). On peut donc attendre des pertes de sensibilité au contraste au moins aussi fortes que dans la SEP après névrite optique, sans pouvoir en prédire le profil.

## Conséquences pour le design

### Fréquences spatiales

Le modèle CSF a 3 paramètres libres (CSp, SFp, largeur à droite). Pour estimer le pic et les deux côtés, il faut au moins 5 SF, réparties des deux côtés du pic et jusqu'à la limite de résolution. Roelofzen en utilise 6. Comme la perte peut toucher les deux extrémités, la gamme doit rester large.

Trois éléments guident le choix :

- **Le pic comportemental des pilotes** est vers 0,35-0,42 c/deg, bien plus bas que les 2-3 c/deg habituels. C'est probablement lié à notre stimulus et à sa taille. Il faut donc des SF nettement en dessous pour le côté gauche.
- **16 c/deg est proche de la limite d'échantillonnage de l'écran** et presque invisible pour sub-02 (seuil vers 75 %). Les patients ne la verront pas.
- **Les études cliniques** ne testent rien au-delà d'environ 12 c/deg, sauf pour la limite d'acuité.

Proposition : **0,08 – 0,2 – 0,5 – 1,25 – 3,2 – 8 c/deg**, avec un facteur de 2,5 entre deux SF voisines. 8 c/deg reste sur le côté droit pour les contrôles (sub-01 a un seuil d'environ 5 % à 5 c/deg) et marque la limite de résolution pour les patients. Si on veut pouvoir détecter une perte localisée aux SF moyennes, il faut passer à **7 SF**, avec un facteur d'environ 2,1.

### Contrastes

Les patients perdent en moyenne 0,2 log, et bien plus à certaines SF ou après une névrite optique. Le haut de la gamme est donc indispensable : il faut aller jusqu'à **100 %**. En bas, rien n'est utile sous environ la moitié du meilleur seuil des contrôles. Chez les pilotes, ce meilleur seuil est d'environ 0,9-1 % (sub-01, 0,16-0,5 c/deg), donc le minimum utile est vers **0,5 %**. Les contrastes à 0,25-0,39 % actuels ne servent à rien. Ils sont aussi mal affichés : en 8 bits, un pas de niveau de gris vaut environ 0,8 % de contraste de Michelson autour du gris moyen, et c'est pour ça que les 3 contrastes les plus bas sortent identiques.

Proposition : **12 niveaux espacés d'un facteur 1,6 environ, de 0,5 à 100 %**, avec un affichage à plus de 8 bits. Le ProPixx a des modes à haute profondeur de couleur, à confirmer sur votre installation. Une alternative est une plage propre à chaque SF, réglée sur une CSF de contrôles, qui descend d'un facteur 2 sous leur seuil et monte jusqu'à 100 % partout. On évite ainsi les essais clairement invisibles aux SF extrêmes, tout en couvrant les patients.

Pour la psychophysique, avec des courbes aussi raides que chez les pilotes, il faudrait plus de niveaux et moins de répétitions. Le seuil serait alors moins dépendant de l'espacement des contrastes, à condition d'ajuster les réponses avec un modèle de CSF sur l'ensemble des SF (comme la qCSF), et non seuil par seuil. Les études du labo de Sam Ling montrent que le fit IRM sur modèle supporte très bien ce type d'échantillonnage.

### Ordre et adaptation

Les rampes en blocs mélangent la réponse au contraste et l'état d'adaptation ([Vinke 2022](https://doi.org/10.1523/JNEUROSCI.0106-21.2021)). Chez nos pilotes, l'effet du sens de la rampe est mélangé avec la position dans le bloc. Si on garde des rampes, il faut au minimum alterner leur sens d'un bloc à l'autre. Une séquence pseudo-aléatoire, identique d'un run à l'autre pour pouvoir moyenner, avec une adaptation contrôlée, est l'option la plus propre, mais elle change davantage le paradigme.

## Ce qui reste ouvert

- **Le nombre optimal de SF et de contrastes pour un fit nCSF** n'a jamais été testé, ni chez des contrôles ni chez des patients. Les plans publiés vont de 2 SF × 4 contrastes à 6 SF × 12 contrastes, et la fiabilité test-retest n'est rapportée que pour neuroCSF, qui demande plusieurs paires de runs.
- **Le lien entre CSF neuronale et CSF comportementale chez les patients** n'est pas établi. Roelofzen et Goulet le signalent tous les deux comme à valider.
- **Le profil de perte dans la MOGAD** est inconnu.

Une simulation du design sur nos paramètres de pilotes, avec des patients simulés (perte globale de 0,2 à 0,5 log, perte aux SF hautes, et pic décalé vers les basses SF), permettrait de choisir entre ces options avant de scanner.
