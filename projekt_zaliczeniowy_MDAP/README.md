# Analiza wariantów genetycznych SARS-CoV-2 z wykorzystaniem systemów zarządzania przepływem pracy

Projekt zaliczeniowy z przedmiotu **Zarządzanie procesami analizy danych (MDAP)**.

---
## Opis projektu

Celem projektu było znalezienie mutacji w genomie wirusa SARS-CoV-2. Analizowałam dane z próbki
**BioSample SAMN33344176**: 10 przebiegów sekwencjonowania (SRR23609077–SRR23609086, Illumina, odczyty
sparowane). Odczyty porównałam z genomem referencyjnym **Wuhan-Hu-1** (Ensembl ASM985889v3, sekwencja
MN908947.3, która jest identyczna z NC_045512.2 z NCBI).

Potok napisałam w dwóch systemach: w **Snakemake** (plik `Snakefile`) i w **Nextflow**
(plik `potok_SARS_CoV_2.nf`). Obie wersje przechodzą przez te same etapy:

1. **Pobranie danych** – odczyty z NCBI (sra-tools) i genom z Ensembl (`wget`), skrypt `scripts/pobranie_danych.sh`.
2. **Kontrola jakości i przygotowanie odczytów** – FastQC przed i po przycięciu, przycinanie, filtrowanie
   i usuwanie adaptorów programem fastp.
3. **Przygotowanie genomu referencyjnego** – indeks BWA i indeks FASTA (samtools).
4. **Mapowanie** – BWA mem, sortowanie i indeksowanie plików BAM, ocena pokrycia genomu (samtools).
5. **Detekcja wariantów** – bcftools.

Na końcu MultiQC zbiera wyniki wszystkich etapów w jeden raport.

Do dopasowania odczytów do genomu wybrałam program BWA, a nie STAR, którego używaliśmy na zajęciach. STAR jest przeznaczony dla organizmów takich jak człowiek, u których geny są podzielone na kawałki. Genom wirusa nie ma takiego podziału, a BWA to standardowy program do wyszukiwania mutacji.
Mutacje wykrywa program bcftools, z ustawieniem dla organizmów, które mają tylko jedną kopię genomu, tak jak wirus (`--ploidy 1`).

---

## 1. Uruchomienie

Do uruchomienia potrzebny jest Linux (pracowałam w WSL Ubuntu), Apptainer, graphviz oraz trzy środowiska conda: `sratools` (sra-tools 3.4.1), `mdap` (Snakemake 9.24.0) i `nextflow` (Nextflow 25.04.2).
Same programy analizy działają w kontenerach, które pobierają się przy pierwszym uruchomieniu.
Wszystkie polecenia wpisuje się w głównym katalogu projektu.

**Pobranie danych** (etap 1):

```bash
conda activate sratools
bash scripts/pobranie_danych.sh
```

**Snakemake** (etapy 2–5, raport i graf DAG):

```bash
conda activate mdap
snakemake -n                                   # suchy przebieg - lista zadań
snakemake --use-apptainer --cores 4            # uruchomienie potoku
snakemake --dag | dot -Tpng > reports/snakemake_dag.png
snakemake --report reports/snakemake_raport.html
```

**Nextflow** (etapy 2–5, raporty i graf DAG):

```bash
conda activate nextflow
mkdir -p $HOME/apptainer_tmp
export APPTAINER_TMPDIR=$HOME/apptainer_tmp
nextflow run potok_SARS_CoV_2.nf \
    -with-report reports/nextflow_raport.html \
    -with-timeline reports/nextflow_timeline.html \
    -with-trace reports/nextflow_trace.txt \
    -with-dag reports/nextflow_dag.png
```

Zmienna `APPTAINER_TMPDIR` mówi Apptainerowi, gdzie rozpakowywać obrazy kontenerów. Bez niej w WSL
zapełniał się mały katalog `/tmp` i Nextflow kończył się błędem `No space left on device`.

---

## 2. Struktura katalogów i plików

```
projekt_zaliczeniowy_MDAP/
├── README.md                  # dokumentacja
├── .gitignore                 # pliki pomijane przez git
├── Snakefile                  # potok Snakemake (14 reguł)
├── config.yaml                # konfiguracja Snakemake
├── potok_SARS_CoV_2.nf        # potok Nextflow (13 procesów)
├── nextflow.config            # konfiguracja Nextflow
├── scripts/
│   └── pobranie_danych.sh     # etap 1: pobranie danych
├── input/                     # pliki FASTQ
│   └── .gitkeep
├── references/                # genom referencyjny, adnotacje GTF, indeksy
├── reports/                   # raporty przykładowego wykonania i grafy DAG
├── output_snakemake/          # wyniki Snakemake
└── output_nextflow/           # wyniki Nextflow
```

W repozytorium katalog `input/` jest pusty – jest w nim tylko plik `.gitkeep`, bo git nie zapisuje pustych
katalogów. Pliki FASTQ i katalogi z wynikami są za duże, żeby je wysyłać; po pobraniu repozytorium dane
tworzy skrypt `scripts/pobranie_danych.sh`, a wyniki – uruchomienie potoku.

---

## 3. Pliki konfiguracyjne

**`config.yaml`** – konfiguracja potoku Snakemake:

```yaml
SAMPLES: ["SRR23609077", "SRR23609078", "SRR23609079", "SRR23609080", "SRR23609081", "SRR23609082", "SRR23609083", "SRR23609084", "SRR23609085", "SRR23609086"]
READS: [1, 2]
multiqc:
  title: "SARS-CoV-2_SAMN33344176"
  comment: "Analiza wariantow SARS-CoV-2, BioSample SAMN33344176"
```
Omówienie:

- `SAMPLES` – lista analizowanych przebiegów; żeby dodać albo usunąć próbkę, wystarczy zmienić tę listę,
- `READS` – numery plików w parze (`_1` i `_2`),
- `multiqc` – tytuł i komentarz raportu MultiQC.

**`nextflow.config`** – konfiguracja potoku Nextflow: włącza kontenery Apptainer, przekazuje zmienną
`APPTAINER_TMPDIR` i pozwala uruchomić najwyżej 4 procesy naraz. Pozostałe ustawienia (pliki wejściowe,
genom, katalog wyników, liczba wątków) są zapisane jako parametry `params` na początku pliku
`potok_SARS_CoV_2.nf`.

**`.gitignore`** – lista plików, których nie wysyłam do repozytorium (pliki FASTQ, wyniki, katalogi robocze).

---

## 4. Pliki wejściowe

Dane sekwencjonowania to 20 plików `input/SRR..._1.fastq.gz` i `input/SRR..._2.fastq.gz` (10 przebiegów,
razem ok. 98 MB). Skrypt `scripts/pobranie_danych.sh` pobiera je z NCBI programem `prefetch`, zamienia
na FASTQ programem `fasterq-dump --split-files` i kompresuje.

Ten sam skrypt pobiera z Ensembl genom referencyjny `references/Sars_cov_2.ASM985889v3.dna.toplevel.fa`
(29 903 pz) i adnotacje genów `references/Sars_cov_2.ASM985889v3.101.gtf`.

---

## 5. Pliki wyjściowe

Oba potoki tworzą te same pliki – Snakemake w katalogu `output_snakemake/`, a Nextflow w `output_nextflow/`.
Wyniki są podzielone na podkatalogi według etapów:

- `fastqc_raw/` – raporty FastQC dla surowych odczytów (etap 2),
- `trimmed/` – odczyty po przycięciu i raporty fastp (etap 2),
- `fastqc_trimmed/` – raporty FastQC po przycięciu (etap 2),
- `references/` – indeksy genomu BWA i FASTA (etap 3; Snakemake zapisuje je w katalogu `references/` projektu),
- `bam/` – posortowane pliki BAM z indeksami (etap 4),
- `stats/` – statystyki mapowania (`_flagstat.txt`), pokrycie genomu (`_coverage.txt`) i głębokość pokrycia
  w każdej pozycji (`_depth.txt`) (etap 4),
- `variants/` – wykryte warianty w formacie VCF (`.vcf.gz`) i ich statystyki (etap 5),
- `multiqc/` – zbiorczy raport `multiqc_report.html`.

---

## 6. Raport przykładowego wykonania i graf DAG

W katalogu `reports/` są wyniki przykładowego uruchomienia obu potoków dla wszystkich 10 przebiegów.

Snakemake: raport `snakemake_raport.html` (wykonane reguły, czasy, kod; 124 zadania) i graf zadań
`snakemake_dag.png`.

Nextflow: raport `nextflow_raport.html` (czas, użycie procesora i pamięci; 103 zadania, ok. 9 minut),
oś czasu `nextflow_timeline.html`, tabela zadań `nextflow_trace.txt` i graf `nextflow_dag.png` z procesami,
kanałami i operatorami.

---


## 7. Wyniki

Prawie wszystkie odczyty (ponad 99%) udało się dopasować do genomu wirusa. Jeden przebieg obejmuje jednak
tylko niewielką część genomu (od 1,4% do 18%), bo odczyty układają się w krótkie fragmenty z przerwami
między nimi. Każdy przebieg obejmuje inne fragmenty, dlatego wszystkie 10 przebiegów razem obejmuje
około połowy genomu (51,4%). Mutacji można było szukać tylko w tej połowie.

Najczęściej powtarzała się zmiana A29871G: w pozycji 29 871 wirus ma literę G zamiast A. Pojawiła się
w 4 przebiegach i za każdym razem potwierdziło ją kilkaset odczytów. Leży jednak na samym końcu genomu,
w obszarze 29 804–29 903, który według zaleceń De Maio i in. (2020, virological.org) pomija się
w analizach SARS-CoV-2, bo często pojawiają się tam błędy techniczne. Dlatego nie traktuję jej jako
pewnej mutacji.

Potok wykrył też cztery inne zmiany: T18900C, A20895T, C25117A oraz usunięcie jednej litery A za pozycją
25 382 (TAAA → TAA). Każda z nich pojawiła się tylko w jednym przebiegu i tylko w 1–3 odczytach, więc trudno
na nich polegać – najpewniej to przypadkowe błędy sekwencjonowania, a nie prawdziwe mutacje.

Wyniki z obu potoków porównałam ze sobą: Snakemake i Nextflow znalazły te same zmiany w genomie,
więc obie wersje działają tak samo.