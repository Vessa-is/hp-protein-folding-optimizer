# Parashikimi dhe Optimizimi i Strukturës së Proteinave

Projekt akademik që implementon dhe krahason algoritme të ndryshme të optimizimit për problemin e palosjes së proteinave (Protein Folding), duke përdorur modelin HP (Hydrophobic-Polar) në rrjetat diskrete dydimensionale (2D) dhe tredimensionale (3D).

## 1. Përshkrimi i projektit

Qëllimi i këtij projekti është modelimi i procesit të palosjes së proteinave si problem i optimizimit kombinatorik. Duke marrë si hyrje një sekuencë aminoacidesh, programi krijon një përfaqësim të thjeshtuar të proteinës në një rrjetë diskrete dhe kërkon konfigurime që minimizojnë funksionin e energjisë.

Projekti përdor modelin HP dhe tri zgjerime që shtojnë ndërveprime të ngarkesave elektrike, kompaktësi dhe ekspozim hidrofobik.

**Shënim:** Ky është një model i thjeshtuar matematikor dhe llogaritës. Ai nuk është model biologjik i plotë dhe nuk garanton parashikimin e strukturës natyrore tredimensionale të një proteine.

## 2. Modelimi i problemit

### 2.1 Modeli HP

Në modelin bazë, aminoacidet ndahen në dy kategori:

- **H (Hydrophobic):** aminoacide hidrofobike.
- **P (Polar):** aminoacide të tjera, të grupuara në një kategori të vetme.

Proteina paraqitet si një varg pikash në një rrjetë 2D ose 3D. Çdo aminoacid zë një pozicion në rrjetë dhe aminoacidet pasuese lidhen përmes lëvizjeve në pozicione fqinje.

Konfigurimet ku dy aminoacide zënë të njëjtin pozicion refuzohen.

### 2.2 Modelet e energjisë

Implementimi përmban katër modele:

| Modeli | Ndërveprimet |
|---|---|
| HP | Ndërveprimet hidrofobike H-H |
| Extended | H-H, ngarkesa të kundërta dhe të njëjta |
| Full | Ndërveprimet e modelit Extended dhe komponenti i kompaktësisë |
| Solvated | Full plus penalizim për faqet e ekspozuara të aminoacideve hidrofobike |

Energjia më e ulët paraqet një konfigurim më të favorshëm sipas modelit të përdorur.

### 2.3 Funksioni i energjisë

Funksioni i energjisë përfshin:

- Ndërveprimet midis aminoacideve jo të njëpasnjëshme që janë fqinjë në rrjetë.
- Ndërveprimet hidrofobike.
- Ndërveprimet elektrostatike në modelet e zgjeruara.
- Komponentin e kompaktësisë strukturore në modelin Full.
- Penalizimin e ekspozimit hidrofobik në modelin Solvated: `surface ×` numrin e qelizave fqinje bosh rreth aminoacideve H. Ky është një aproksimim diskret i efektit të tretësit, jo një model fizik i kalibruar.

Përplasjet dhe mbivendosjet nuk lejohen dhe refuzohen gjatë ndërtimit të strukturës.

## 3. Algoritmet e implementuara

Projekti implementon pesë algoritme optimizimi:

1. **Brute Force:** eksploron konfigurimet e mundshme për të gjetur zgjidhjen optimale për problemet e përballueshme llogaritëse.
2. **Branch & Bound:** përdor kufij energjetikë për të eliminuar degë të kërkimit që nuk mund të japin zgjidhje më të mirë. Implementimi mbështet modele të caktuara HP ku vlejnë kushtet e kufirit të përdorur.
3. **Beam Search:** ndërton strukturën hap pas hapi dhe në çdo nivel ruan një numër të kufizuar kandidatësh më premtues.
4. **Simulated Annealing:** përdor kërkim lokal dhe probabilitetin e pranimit të zgjidhjeve më pak të favorshme për të shmangur ngecjen në minimumet lokale.
5. **Genetic Algorithm:** përdor popullatë zgjidhjesh, përzgjedhje, kryqëzim, riparim të pasardhësve të pavlefshëm, mutacion dhe elitizëm.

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

### 4.1 Analiza e kompleksitetit

**Formulimi.** Një zgjidhje është një ecje vetëshmangëse me `n` pika në rrjetë: aminoacidet radhazi janë fqinjë ortogonalë, asnjë qelizë nuk përdoret dy herë dhe qelizat e ndaluara shmangen. Objektivi është minimizimi i energjisë së kontakteve jo-radhazi plus, kur aktivizohen, kostoja e vëllimit të kutisë kufizuese dhe kostoja e faqeve H të ekspozuara. Konfigurimet e pavlefshme nuk marrin pikë: ato refuzohen. Një hartë `qelizë → indeks aminoacidi` jep kontroll të shpejtë të përplasjes dhe të fqinjëve; lista e lëvizjeve jep një paraqitje kompakte dhe të riprodhueshme të zgjidhjes.

**Pse këto metoda.** Brute Force përcakton optimumin për zinxhirë të shkurtër dhe shërben si kontroll për algoritmet e tjera. Branch & Bound përdor një kufi optimist mbi kontaktet H-H të mbetura: nëse as skenari më i mirë i mundshëm nuk mund të përmirësojë zgjidhjen aktuale, dega pritet. Ky kufi përdoret vetëm për parametrat ku ndërveprimet e tjera dhe kompaktësia nuk mund të ulin energjinë. Beam Search është i përshtatshëm për zinxhirë më të gjatë sepse mban vetëm `w` prefikse në çdo nivel. Annealing lejon përkohësisht lëvizje më të këqija për të dalë nga minimumet lokale; Genetic ruan një popullatë për eksplorim më të gjerë. Hybrid teston nëse fillimi nga Beam dhe përmirësimi me Genetic/Annealing e përmirëson rezultatin në të njëjtin buxhet.

Le të jetë `n` numri i aminoacideve, `d` dimensioni (2 ose 3), `q = 2d` numri i drejtimeve, `w` gjerësia e Beam Search, `B` buxheti i vlerësimeve dhe `P` madhësia e popullatës. Kufijtë më poshtë janë për implementimin konkret. Një strukturë e plotë ka `n-1` lëvizje. Kontrolli i koordinatave dhe vlerësimi i energjisë së një strukture marrin `O(n)` kohë dhe `O(n)` memorie; shtimi i një aminoacidi te një strukturë e pjesshme përdor `delta()` në `O(1)` për `d` konstant.

| Algoritmi | Koha | Memoria | Arsyeja |
|---|---|---|---|
| Brute Force | `O(q(q-1)^(n-2) * n)` në rastin më të keq | `O(n)` | DFS viziton një numër eksponencial prefiksesh; kontrolli përfundimtar i vëllimit ose strukturës mund të jetë linear. |
| Branch & Bound | Po ai kufi eksponencial në rastin më të keq | `O(n)` | Kufiri i kontakteve të ardhshme pret degë në praktikë, por nuk garanton prerje për çdo sekuencë. Parallogaritja e kufirit merr `O(n²)` kohë. |
| Beam Search | `O(n(qw log(qw) + qw*n))` | `O(wn + qw)` | Çdo nivel gjeneron deri `qw` kandidatë, i rendit dhe kopjon deri `w` harta koordinatash me deri `n` elemente. Testi i deduplikimit ndërton gjithashtu çelësa me madhësi `O(n)`. |
| Simulated Annealing | `O(Bn)` | `O(n + B)` | Çdo lëvizje lokale, kontroll vlefshmërie dhe vlerësim mund të jetë linear; historia mund të ketë deri `B` përmirësime. |
| Genetic Algorithm | `O(B(n + log P))` tipikisht | `O(Pn + B)` | Çdo fëmijë vlerësohet në `O(n)`; përzgjedhja e turneut është e kufizuar, ndërsa renditja e popullatës shton kosto për brez. Historia mund të rritet deri në `B`. |
| Hybrid | Shuma e kostove të tri fazave brenda buxheteve përkatëse | Dominon Beam/GA plus historia | 30% e buxhetit i jepet Beam, 40% Genetic dhe pjesa tjetër Annealing; nuk ka garanci për rezultat më të mirë se secili algoritëm veçmas. |

Për GA, një kufi më i detajuar është `O(Bn + (B/P) P log P)` kur madhësia e brezit është afërsisht `P`; provat e riparimit mund të rrisin numrin e vlerësimeve, por ato numërohen brenda `B`. Riparimi ruan prefiksin e prindit të parë dhe rindërton bishtin me lëvizje legale, duke preferuar drejtimet e prindit të dytë. Për Beam, `w` kontrollon drejtpërdrejt koston dhe memorien, duke hequr garancinë e optimalitetit; implementimi tani ndalon gjenerimin në kufirin `B` të provave. Reduktimi i simetrisë ul numrin e degëve fillestare me një faktor konstant; refuzimi i përplasjeve, deduplikimi dhe Branch & Bound mund të japin fitime të mëdha praktike, por nuk e ndryshojnë kufirin eksponencial të kërkimit ekzakt.

Këto janë kufij asimptotikë, jo parashikime të sakta të sekondave. Koha dhe memoria e matur varen nga sekuenca, dendësia H, dimensioni, parametrat dhe makina. Kjo është arsyeja pse krahasohen edhe rezultatet eksperimentale. Në veçanti, kufiri `O(B(n + log P))` i GA supozon breza me madhësi rreth `P`; popullata që mbushet ngadalë ose shumë riparime mund të ndryshojnë konstantet dhe organizimin e brezave, por çdo provë e fëmijës numërohet në `B`.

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
| `robust_benchmark.py` | Krahasim i përsëritur me sekuenca të përbashkëta dhe referencë ekzakte për raste të vogla |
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

Modeli opsional Solvated, që dallon palosjet me sipërfaqe hidrofobike të ekspozuar:

```bash
py run.py ACDEFGHIKL --mode solvated --dim 3 --budget 2000
```

Ekzekutimi i eksperimenteve:

```bash
py experiments.py
```

Krahasimi i përsëritur me 3 sekuenca për gjatësi dhe 5 fara për algoritmet stokastike:

```bash
py robust_benchmark.py
```

Ky eksperiment ruan `results/robust/raw.csv`, `summary.csv`, `quality_and_runtime.png` dhe `model_comparison.csv`.

Rezultatet e eksperimenteve ruhen në `results/final_3d/`. Parametrat dhe konfigurimi i eksperimenteve mund të ndryshohen në `experiments.py`.

### Ekzekutimi i testeve

```bash
py test_protein.py
```

## 8. Rezultatet eksperimentale

**Protokolli i rezultateve origjinale.** `experiments.py` është konfiguruar me `QUICK = True`: sekuencat e shkallëzimit kanë gjatësi 10, 20, 30 dhe 50, me densitet H rreth 50%; algoritmet stokastike përdorin seed 0 dhe 1. Buxheti është 5,000 prova maksimale për algoritmet heuristike, por ato mund të përdorin më pak. Brute Force/Branch & Bound ekzekutohen vetëm për gjatësi të vogla ku kërkimi ekzakt është praktik. Eksperimentet e densitetit ndryshojnë sekuencën bashkë me densitetin, ndaj nuk izolojnë në mënyrë të përsosur vetëm efektin e densitetit. Skedarët ekzistues `results/final_3d/` janë gjeneruar përpara kufirit të ri të Beam dhe riparimit të GA; ato ruhen si rezultate historike, jo si matje të versionit aktual.

**Protokolli i ri.** `robust_benchmark.py` përdor 3 sekuenca të gjeneruara për secilën gjatësi 8, 10, 12, 20 dhe 40. Të gjithë algoritmet marrin të njëjtën sekuencë për çdo rast; Annealing, Genetic dhe Hybrid përsëriten me 5 fara. Beam është determinist dhe ekzekutohet një herë për sekuencë. Buxheti maksimal është 3,000 prova për algoritëm. Për gjatësitë 8 dhe 10, Brute Force llogarit optimumin dhe CSV ruan boshllëkun `energy - optimum`; çdo rezultat kontrollohet sërish për vlefshmëri dhe energji. Koha dhe kulmi i alokimeve Python maten në të njëjtin ekzekutim për secilin rresht. Kjo jep krahasim më të besueshëm se një sekuencë/farë e vetme, por 3 sekuenca për gjatësi ende nuk përfaqësojnë të gjitha proteinat.

Eksperimenti shtesë `model_comparison.csv` optimizon të njëjtat tri sekuenca me gjatësi 20 në modelet HP, Full dhe Solvated. Energjitë e modeleve nuk krahasohen drejtpërdrejt, sepse kanë funksione objektivi të ndryshme; tabela raporton në vend të kësaj numrin e faqeve H të ekspozuara dhe vëllimin e kutisë. Në këto prova, penalizimi i sipërfaqes e uli mesataren e ekspozimit të GA nga 22.67 (HP) në 21.60 (Solvated), por nuk e uli për Beam (20.67 në të dy modelet). Kjo tregon se shtimi i një termi energjie nuk garanton përmirësim për çdo algoritëm e sekuencë.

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

Përqindjet në tabelën më poshtë janë `100 × (1 - nyjet_BnB / nyjet_Brute)` për **të njëjtën sekuencë**, jo përqindja e të gjitha strukturave teorike të eliminuara. Kolona `pruned` në CSV numëron prefikset e vlefshme ku kufiri ndaloi zgjerimin. `pruned_pct_of_valid` e ndan këtë numër me prefikset e vlefshme të vizituara nga algoritmi; nuk numëron të gjitha pasardhëset që do të kishin dalë nga degët e prera.

Kolona historike `eliminated_pct` në CSV përdor `100 × (1 - explored / [q(q-1)^(n-2)])`. Ky është vetëm një krahasim me hapësirën naive të ecjeve pa kthim të menjëhershëm, **jo** një matje direkte e efektit të pruning. Për gjatësitë e mëdha, rrumbullakimi në `100.0%` fsheh dallimet; grafiku logaritmik `searched_fraction_vs_length.png` është më informues.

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

Në këtë rast Beam Search arriti energji më të ulët se Hybrid. Prandaj eksperimentet nuk dëshmojnë se kombinimi i algoritmeve përmirëson gjithmonë cilësinë. Krahasimi i energjisë vlen brenda të njëjtit model dhe të njëjtës sekuencë; energjitë e modeleve HP, Extended dhe Full kanë shkallë të ndryshme dhe nuk krahasohen drejtpërdrejt. Koha matet në ekzekutimin kryesor, kurse kulmi i memories matet me `tracemalloc` në një ekzekutim të dytë vetëm për seed 0; prandaj ato nuk janë domosdoshmërisht matje të së njëjtës provë dhe memoria nuk përfshin të gjitha alokimet jashtë Python-it.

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

Edhe modeli Solvated mbetet një abstraksion i thjeshtuar në rrjetë; penalizimi i faqeve H të ekspozuara nuk është kalibruar me struktura eksperimentale. Këto modele nuk përfshijnë të gjitha ndërveprimet fizike dhe kimike që ndikojnë në strukturën reale të proteinave dhe nuk duhen interpretuar si parashikim biologjik me saktësi atomike.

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
