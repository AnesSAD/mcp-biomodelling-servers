# Réponse dynamique d'une tumeur de la prostate : rapport de synthèse

## Conclusion

**Le modèle ne permet pas de conclure sur la survie ni sur la prolifération de cette tumeur.** Il prédit 100 % d'apoptose et 100 % de prolifération à la fois, aussi bien pour l'état sauvage que pour la tumeur. Ce résultat est un artefact de la logique du réseau, pas une propriété biologique.

## 1. Gènes et réseau

| Rôle | Gènes |
|---|---|
| Récepteurs | AR, EGFR |
| Signalisation et survie | PTEN, PIK3CA, AKT1, TP53, MDM2 |
| Apoptose | BCL2, BAX, CASP9, CASP3 |
| Cycle cellulaire | MYC, E2F1, RB1, CDKN1A |

- Source : OmniPath, interactions directes et signées (NeKo). Construction initiale : 54 arêtes.
- Curation validée : 8 signes fixés et 12 arêtes supprimées, soit 42 arêtes en une seule composante.
- Deux signes relèvent d'un choix d'expert contre une partie des bases : AKT1 inhibe CDKN1A, CDKN1A active RB1.

## 2. Données moléculaires

Patient **TCGA-KK-A7AU-01**, cohorte TCGA Prostate Adenocarcinoma (PanCancer Atlas, cBioPortal).

- **Pertes de fonction :** PTEN (délétion profonde) et TP53 (mutation d'épissage p.X307_splice).
- **Expression ARN** (RSEM, log2(x+1), normalisée entre 0 et 1 sur 493 échantillons) :

| PTEN | TP53 | CDKN1A | BCL2 | EGFR | PIK3CA | MDM2 | AR | MYC | RB1 | BAX | AKT1 | E2F1 | CASP3 | CASP9 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0,00 | 0,00 | 0,07 | 0,11 | 0,12 | 0,12 | 0,14 | 0,41 | 0,44 | 0,61 | 0,63 | 0,63 | 0,70 | 0,80 | 0,90 |

## 3. Chaîne d'opérations et flux de données

| Étape | Outil | Entrée | Sortie |
|---|---|---|---|
| Reconstruction et curation | NeKo | 15 gènes | réseau signé, `prad_validated.bnet` |
| Modèle logique | MaBoSS | BNET | `.bnd`/`.cfg` avec les nœuds Apoptosis et Proliferation |
| Paramétrage | script | `.bnd`/`.cfg` | `prad_generic.bnd`/`.cfg` (vitesses à 1) |
| Profils | PROFILE | mutations, CNA, matrice ARN | profil `mutants`, profil `rates_basic` (facteur 100) |
| Personnalisation et simulation | PROFILE | modèle et profils | probabilités, 10 000 trajectoires, graine 0 |

Règle logique : un gène est actif si au moins un activateur est actif et aucun inhibiteur. Apoptosis = CASP3. Proliferation = MYC ET E2F1. Les mutations s'appliquent après l'ARN et bloquent PTEN et TP53 à zéro.

## 4. Résultats

| Simulation (sans traitement) | Temps final | Apoptose | Prolifération |
|---|---|---|---|
| État sauvage | 100 | 100 % | 100 % |
| Mutations seules | 100 | 100 % | 100 % |
| ARN seul | 100 | 97,3 % | 97,2 % |
| Mutations + ARN | 100 | 97,6 % | 97,4 % |
| Mutations + ARN | 1 000 | 100 % | 100 % |

Les écarts à t = 100 sont transitoires. Ils ne traduisent qu'une vitesse de convergence différente.

## 5. Pourquoi le modèle sature

L'énumération complète des états montre **un seul état stable**, identique avec et sans perte de PTEN et TP53 : MDM2, CASP9, CASP3, MYC et E2F1 actifs.

- Une boucle s'auto-entretient : CASP3 active MDM2, qui active E2F1, qui active CASP3 et CASP9.
- CASP3 inhibe AKT1 : le signal de survie ne peut pas se rétablir.
- CASP3 et MDM2 inhibent RB1, ce qui libère E2F1 et MYC.
- Le réseau n'a aucune entrée externe, donc rien ne distingue deux contextes à long terme.

## 6. Piste de correction (testée à part, non appliquée)

Trois règles modifiées sur une copie du modèle, pour représenter la voie mitochondriale :

- MDM2 activé par AKT1 seul ;
- CASP3 activé par CASP9 seul ;
- CASP9 activé par BAX (au lieu de E2F1), toujours inhibé par AKT1.

| Attracteur | Apoptose | Prolifération |
|---|---|---|
| Sauvage | active | active |
| PTEN et TP53 perdus | inactive | oscillante (E2F1 oscille, MYC actif) |

La variante distingue la tumeur sur l'apoptose. La prolifération de l'état sauvage reste à corriger. Ces règles ne sont pas validées et aucun résultat de la section 4 ne les utilise.

## 7. Limites

- Un seul patient, aucune validation expérimentale. Résultats à usage de recherche, non cliniques.
- Sans table OncoKB ni table de gènes drivers, les mutations non tronquantes de la cohorte restent sans valeur.
- La matrice ARN contient quelques valeurs négatives ; les 15 gènes du modèle sont tous renseignés.
- Le serveur MaBoSS installé (2.5.2) ne lit pas le transfert NeKo 2.2 : le modèle a été chargé depuis le BNET, sans le lien de provenance automatique.
