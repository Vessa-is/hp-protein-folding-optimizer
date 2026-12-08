# Parashikimi dhe Optimizimi i Strukturës së Proteinave

Projekt akademik që implementon dhe krahason algoritme të ndryshme të optimizimit për problemin e palosjes së proteinave (Protein Folding), duke përdorur modelin HP (Hydrophobic-Polar) në rrjetat diskrete dydimensionale (2D) dhe tredimensionale (3D).

## 1. Përshkrimi i projektit

Qëllimi i këtij projekti është modelimi i procesit të palosjes së proteinave si problem i optimizimit kombinatorik. Duke marrë si hyrje një sekuencë aminoacidesh, programi krijon një përfaqësim të thjeshtuar të proteinës në një rrjetë diskrete dhe kërkon konfigurime që minimizojnë funksionin e energjisë.

Projekti përdor modelin HP, si dhe dy zgjerime të tij që përfshijnë ndërveprime të ngarkesave elektrike dhe një komponent të kompaktësisë strukturore.

**Shënim:** Ky është një model i thjeshtuar matematikor dhe llogaritës. Ai nuk është model biologjik i plotë dhe nuk garanton parashikimin e strukturës natyrore tredimensionale të një proteine.

## 2. Modelimi i problemit

### 2.1 Modeli HP

Në modelin bazë, aminoacidet ndahen në dy kategori:

- **H (Hydrophobic):** aminoacide hidrofobike.
- **P (Polar):** aminoacide të tjera, të grupuara në një kategori të vetme.

Proteina paraqitet si një varg pikash në një rrjetë 2D ose 3D. Çdo aminoacid zë një pozicion në rrjetë dhe aminoacidet pasuese lidhen përmes lëvizjeve në pozicione fqinje.

Konfigurimet ku dy aminoacide zënë të njëjtin pozicion refuzohen.

### 2.2 Modelet e energjisë

Implementimi përmban tri modele:

| Modeli | Ndërveprimet |
|---|---|
| HP | Ndërveprimet hidrofobike H-H |
| Extended | H-H, ngarkesa të kundërta dhe të njëjta |
| Full | Ndërveprimet e modelit Extended dhe komponenti i kompaktësisë |

Energjia më e ulët paraqet një konfigurim më të favorshëm sipas modelit të përdorur.

### 2.3 Funksioni i energjisë

Funksioni i energjisë përfshin:

- Ndërveprimet midis aminoacideve jo të njëpasnjëshme që janë fqinjë në rrjetë.
- Ndërveprimet hidrofobike.
- Ndërveprimet elektrostatike në modelet e zgjeruara.
- Komponentin e kompaktësisë strukturore në modelin Full.

Përplasjet dhe mbivendosjet nuk lejohen dhe refuzohen gjatë ndërtimit të strukturës.

## 3. Algoritmet e implementuara

Projekti implementon pesë algoritme optimizimi:

1. **Brute Force:** eksploron konfigurimet e mundshme për të gjetur zgjidhjen optimale për problemet e përballueshme llogaritëse.
2. **Branch & Bound:** përdor kufij energjetikë për të eliminuar degë të kërkimit që nuk mund të japin zgjidhje më të mirë. Implementimi mbështet modele të caktuara HP ku vlejnë kushtet e kufirit të përdorur.
3. **Beam Search:** ndërton strukturën hap pas hapi dhe në çdo nivel ruan një numër të kufizuar kandidatësh më premtues.
4. **Simulated Annealing:** përdor kërkim lokal dhe probabilitetin e pranimit të zgjidhjeve më pak të favorshme për të shmangur ngecjen në minimumet lokale.
5. **Genetic Algorithm:** përdor popullatë zgjidhjesh, përzgjedhje, kryqëzim, mutacion dhe elitizëm.

### Algoritmi Hybrid

Përveç algoritmeve individuale, është implementuar një qasje hibride që kombinon:

- Beam Search për gjenerimin e konfigurimeve fillestare;
- Genetic Algorithm për eksplorimin dhe përmirësimin e zgjidhjeve;
- Simulated Annealing për optimizimin e mëtejshëm lokal.

## 4. Optimizimi dhe reduktimi i hapësirës së kërkimit

Për të përmirësuar efikasitetin llogaritës janë përdorur disa teknika:

- Reduktimi i simetrisë së konfigurimeve.
- Refuzimi i konfigurimeve me mbivendosje.
- Lëvizjet lokale për përmirësimin e strukturës.
- Llogaritja inkrementale e ndryshimit të energjisë.
- Dedublikimi i gjendjeve në Beam Search.
- Prerja e degëve në Branch & Bound.

Hapësira teorike naive e kërkimit përdoret si pikë referimi për analizimin e kompleksitetit të problemit. Kjo hapësirë nuk është e barabartë me numrin e saktë të strukturave të vlefshme, sepse jo të gjitha ecjet në rrjetë shmangin vetë-përplasjen.

## 5. Teknologjitë dhe mjetet

- **Python** – implementimi i algoritmeve dhe modelimit.
- **Matplotlib** – vizualizimi i strukturave dhe rezultateve eksperimentale.
- **CSV** – ruajtja dhe analiza e rezultateve.
- **Git dhe GitHub** – menaxhimi i versioneve dhe publikimi i projektit.

## 6. Struktura e projektit

| Skedari | Përshkrimi |
|---|---|
| `protein.py` | Modeli i proteinës, aminoacidet, rrjeta dhe funksioni i energjisë |
| `moves.py` | Lëvizjet dhe transformimet lokale |
| `brute.py` | Brute Force dhe Branch & Bound |
| `beam.py` | Algoritmi Beam Search |
| `annealing.py` | Simulated Annealing |
| `genetic.py` | Genetic Algorithm |
| `hybrid.py` | Algoritmi Hybrid |
| `run.py` | Ndërfaqja e ekzekutimit përmes terminalit |
| `visualize.py` | Vizualizimi i strukturave |
| `experiments.py` | Eksperimentet dhe krahasimi i algoritmeve |
| `benchmark.py` | Testet krahasuese me sekuenca benchmark |
| `test_protein.py` | Testet e funksionalitetit dhe konsistencës |

Rezultatet dhe grafikat eksperimentale ruhen në dosjen `results/`.

## 7. Instalimi dhe ekzekutimi

### Kërkesat

- Python 3
- pip
- Matplotlib

Instalimi i varësisë:

```bash
pip install matplotlib
```

### Ekzekutimi bazë

Për të ekzekutuar programin me një sekuencë aminoacidesh:

```bash
py run.py ACDEFGHIKL
```

### Shembuj të tjerë

Ekzekutimi në rrjetë 3D me modelin HP:

```bash
py run.py ACDEFGHIKL --dim 3 --mode hp --budget 2000
```

Ekzekutimi me modelin Extended:

```bash
py run.py KAADK --mode extended --dim 2 --budget 2000
```

Ekzekutimi me modelin Full:

```bash
py run.py KAADK --mode full --dim 3 --budget 2000
```

Ekzekutimi i eksperimenteve:

```bash
py experiments.py
```

Rezultatet e eksperimenteve ruhen në `results/final_3d/`. Parametrat dhe konfigurimi i eksperimenteve mund të ndryshohen në `experiments.py`.

### Ekzekutimi i testeve

```bash
py test_protein.py
```

## 8. Rezultatet eksperimentale

Eksperimentet përfshijnë:

- Krahasimin e algoritmeve sipas energjisë dhe kohës së ekzekutimit.
- Analizën e numrit të konfigurimeve të eksploruara.
- Matjen e memories së përdorur.
- Krahasimin e rezultateve për gjatësi të ndryshme të sekuencave.
- Analizën e ndikimit të dendësisë së aminoacideve hidrofobike.
- Krahasimin e rrjetave 2D dhe 3D.
- Krahasimin e modeleve të ndryshme të energjisë.
- Analizën e efektivitetit të Branch & Bound kundrejt Brute Force.

### Rezultati i reduktimit të kërkimit

Në eksperimentet e kryera për modelin HP, Branch & Bound dhe Brute Force kanë gjetur të njëjtën energji optimale për secilin rast të testuar.

| Gjatësia | Brute Force | Branch & Bound | Reduktimi i nyjeve të eksploruara |
|---:|---:|---:|---:|
| 6 | 154 | 19 | 87.66% |
| 8 | 2,978 | 13 | 99.56% |
| 10 | 63,670 | 274 | 99.57% |

### Rezultatet për sekuencat me gjatësi 50

Në konfigurimin eksperimental të përdorur, rezultatet mesatare të energjisë ishin:

| Algoritmi | Energjia mesatare |
|---|---:|
| Beam Search | -18 |
| Hybrid | -16 |
| Genetic Algorithm | -15.5 |
| Simulated Annealing | -14.5 |

Vlerat më të ulëta të energjisë janë më të favorshme sipas funksionit të përdorur. Algoritmet stokastike janë ekzekutuar me dy fara të ndryshme (seeds), prandaj këto rezultate paraqesin një krahasim fillestar dhe jo një renditje përfundimtare universale.

### Grafikat

Grafikat dhe të dhënat e plota gjenden në `results/final_3d/`, përfshirë:

- `energy_vs_length.png`
- `runtime_vs_length.png`
- `explored_vs_length.png`
- `memory_vs_length.png`
- `convergence.png`
- `pruning_effect.png`
- `density_comparison.png`
- `beam_sweep.png`

## 9. Kufizimet dhe zhvillimet e ardhshme

Modeli HP është një abstraksion i thjeshtuar i proteinave dhe nuk përfshin të gjitha ndërveprimet fizike dhe kimike që ndikojnë në strukturën reale të tyre.

Algoritmet heuristike nuk garantojnë gjetjen e optimumit global. Branch & Bound garanton optimalitet vetëm kur plotësohen kushtet e vlefshmërisë së kufirit të implementuar dhe kërkimi përfundon plotësisht.

Zhvillimet e ardhshme mund të përfshijnë:

- Përmirësimin e funksionit të energjisë.
- Eksperimente me më shumë sekuenca dhe përsëritje.
- Përmirësimin e strategjive të kërkimit.
- Krahasimin me modele dhe rezultate biologjike referuese.
- Optimizimin e përdorimit të memories dhe kohës.

## 10. Përfundim

Projekti demonstron përdorimin e algoritmeve të ndryshme të kërkimit dhe optimizimit për problemin e palosjes së proteinave në modelin HP. Përmes krahasimit eksperimental vlerësohen kompromiset midis cilësisë së zgjidhjes, kohës së ekzekutimit dhe përdorimit të memories.

Rezultatet tregojnë rëndësinë e teknikave të reduktimit të hapësirës së kërkimit, veçanërisht Branch & Bound, si dhe potencialin e kombinimit të algoritmeve heuristike për përmirësimin e zgjidhjeve.

---

**Depoja e projektit:**  
https://github.com/Vessa-is/hp-protein-folding-optimizer
