# Keplerian Tomato Traveling Salesperson (KTTSP)

Projekt për lëndën Dizajni dhe Analiza e Algoritmeve (DAA). Autori: Altin Sollova.

Zgjidhje për tri instanca (Small, Medium, Large) të problemit *SpOC 4: Keplerian Tomato Traveling
Salesperson* (ESA Advanced Concepts Team, GECCO 2026).

## Problemi

Rreth Hënës rrotullohen `N` domate në orbita Kepleriane. Një anije duhet t'i vizitojë të gjitha, një herë
secilën, sa më shpejt. Për çdo kalim zgjidhim nisjen `t` dhe kohën e fluturimit `tof`; ΔV llogaritet me
problemin e Lambert-it. Çdo kalim duhet të ketë ΔV ≤ 100 m/s, përveç 5 kalimeve që lejohen deri në
600 m/s. Minimizojmë ditën e mbërritjes te domatja e fundit. Është një TSP me kosto që varet nga koha,
pra NP-i vështirë.

## Rezultatet

| Instanca | Domate | f (ditë) | Përjashtime |
|---|---|---|---|
| Small (`easy.kttsp`) | 49 | **164.039** | 4 nga 5 |
| Medium (`medium.kttsp`) | 181 | **225.577** | 4 nga 5 |
| Large (`large.kttsp`) | 1051 | **393.377** | 4 nga 5 |

Të tre zgjidhjet kalojnë `checkofficial.py`, që përdor klasën zyrtare të organizatorëve.

Rezultatet nuk janë optimale. Nga faqet publike të ekipeve në Optimise (të lexuara pa hapur vetë tabelën e
renditjes) ekipet e para kanë p.sh. 101.653 d dhe 108.772 d për Small dhe 161.54 d për Medium. Vlerat e
Large nuk i gjeta. Asnjë zgjidhje nuk është dorëzuar në platformë.

## Si ta ekzekutosh

Kërkesat: Python 3.10, `numpy`, `pykep` 2.x. Skedari `util_user.py` është i organizatorëve (repository
SpOC4) dhe duhet të jetë në të njëjtën dosje.

```
python kttsp_block.py easy.kttsp small
python checkofficial.py easy.kttsp x_small.json

python kttsp_block.py medium.kttsp medium
python improve_ladder3.py medium.kttsp x_medium.json x_medium_v4.json shkalla1,shkalla2,eq_large,po_large,po_small,re_large,re_small
python checkofficial.py medium.kttsp x_medium_v4.json

python kttsp_large.py large.kttsp large 6 8
python improve_ladder3.py large.kttsp x_large.json x_large_v2.json shkalla1,shkalla2
python kttsp_large1.py large.kttsp x_large_v2.json x_large_v3.json 60 6 2
python checkofficial.py large.kttsp x_large_v3.json
```

Analizat: `analyze_large.py <instanca>` (struktura) dhe `leg_report.py <instanca> <zgjidhja>` (ku shkon
koha, sipas blloqeve). Large merr disa orë në total.

## Çfarë gjeta te të dhënat

1. Dy madhësi orbitash (a ≈ 3.75·10⁶ m dhe a ≈ 1.5·10⁷ m). Kalimi mes tyre kërkon zakonisht përjashtim.
2. Grupe me të njëjtin plan orbital: ekuatorial, polar, retrograd, secili me pjesë të vogël dhe të madhe.
3. Dy "shkallë" domatesh me inklinim që ndryshon pak nga njëra te tjetra. Në zgjidhjen e parë ato zinin
   rreth 48% të kohës te Medium dhe rreth 83% te Large.

## Algoritmi

**Kalimi me arritje më të hershme.** Për një rend të fiksuar, arritja më e hershme nuk është kurrë më e
keqe, sepse mund të presësh. Prandaj çdo gjendje mban vetëm kohën më të hershme.

**Plani me blloqe.** Domatet ndahen në 8 blloqe sipas orbitës (6 grupe + 2 shkallë). Rendi i blloqeve
caktohet nga struktura; brenda një blloku kërkimi në thellësi zgjedh domaten që arrihet më shpejt. Te Large
provohen vetëm `K` më të afërtat në hapësirë, që kërkimi të mos zgjasë shumë.

**Programim dinamik mbi shkallët.** Gjendja është *(domatet e vizituara, domatja aktuale)*; lejohen vetëm
domate jo më shumë se 2 pozicione përpara asaj më të hershmes së pavizituar, kështu mbeten rreth 8 gjendje
për shtresë. Rendi i ri pranohet vetëm nëse `f` bie.

**Rindërtimi i blloqeve pas shkallëve (Large).** DP-ja uli shkallët nga 688 d në 271 d, por `f` ra vetëm
nga 826.044 në 824.951 d. `leg_report.py` tregoi shkakun: blloqet pas shkallëve (`po_large`, `re_large`)
u rritën nga rreth 29 d në 247 d dhe 217 d, sepse rendi i tyre ishte gjetur për fazat e vjetra të orbitave.
Kur shkallët mbarojnë më herët, domatet janë në faza të tjera. Rregullimi (`kttsp_large1.py`): mbahet
prefiksi deri në fund të shkallës 1 dhe pastaj ri-zgjidhen `po_large + po_small`, shkalla 2 (DP) dhe
`re_large + re_small` nga gjendja e re. Rezultati: 393.377 d.

## Versionet

| Skedari | Ideja | Rezultati |
|---|---|---|
| `kttsp_solver.py` – `kttsp_solver6.py` | Greedy, backtracking, variante të para | Small 172.479 d |
| `kttsp_block.py` | Plani me blloqe | Small 164.039 d, Medium 308.654 d |
| `improve_ladder.py` – `improve_ladder3.py` | DP mbi shkallët, pastaj mbi grupet e tjera; orari nis nga kalimet e DP-së | Medium 225.577 d |
| `kttsp_large.py` | Plani me blloqe, `K` kandidatë për hap | Large 826.044 d |
| `improve_ladder3.py` mbi Large | DP mbi shkallët | Large 824.951 d |
| `kttsp_large1.py` | Ri-zgjidh blloqet pas shkallëve | Large 393.377 d |

Gabimi më i dobishëm: te Medium orari rillogaritej me kërkim më të dobët se DP-ja, ndaj përmirësimi doli
vetëm 5 d; kur orari nisi nga kalimet e DP-së, f ra në 265 d.

## Kufizimet

- Plani fikson rendin e blloqeve dhe DP-ja ndryshon vetëm afër rendit të parë (dritare 2); nuk është
  kërkim global. Blloqet para shkallës 1 nuk janë riprovuar.
- Rindërtimi te Large është lakmitar (`K` kandidatë, B=2). Faza e fundit ngeci një herë dhe skripti ruan
  pika kontrolli (`.ckpt.json`) për rinisje.
- Ide: dritare më e madhe për DP-në, rend tjetër i blloqeve, përdorim më i mirë i përjashtimeve.

## Burimet dhe ndihma

- Problemi, instancat dhe `util_user.py`: SpOC 4, ESA Advanced Concepts Team.
- Kodi dhe analiza u zhvilluan me ndihmën e një asistenti AI (Claude). Programet u ekzekutuan
  dhe rezultatet u verifikuan nga autori në kompjuterin e tij.
