#! /bin/bash
# Projekt zaliczeniowy na przedmiot MDAP - Analiza wariantow genetycznych SARS-CoV-2
# Skrypt pobiera dane sekwencjonowania z NCBI (sra-tools) oraz genom referencyjny i adnotacje z Ensembl.
#
# Uruchomienie (srodowisko sratools):
#   bash scripts/pobranie_danych.sh

set -e

#Definicje katalogow:
INPUT_DIR="input"
REF_DIR="references"
LOG_DIR="logs"

# Przebiegi (SRR) z BioSample SAMN33344176 (BioProject PRJNA936272):
#SAMPLES="SRR23609077"
#Pelna lista przebiegow tej probki:
SAMPLES="SRR23609077 SRR23609078 SRR23609079 SRR23609080 SRR23609081 SRR23609082 SRR23609083 SRR23609084 SRR23609085 SRR23609086"

# Genom referencyjny SARS-CoV-2 Wuhan-Hu-1 (ASM985889v3) z Ensembl:
ENSEMBL_FASTA="https://ftp.ensemblgenomes.ebi.ac.uk/pub/viruses/fasta/sars_cov_2/dna/Sars_cov_2.ASM985889v3.dna.toplevel.fa.gz"
ENSEMBL_GTF="https://ftp.ensemblgenomes.ebi.ac.uk/pub/viruses/gtf/sars_cov_2/Sars_cov_2.ASM985889v3.101.gtf.gz"

# Tworzenie 3 katalogow:
mkdir -p $INPUT_DIR
mkdir -p $REF_DIR
mkdir -p $LOG_DIR

# Funkcja do logowania:
log() {
    echo "$(date +'%Y-%m-%d %H:%M:%S') - $1" | tee -a $LOG_DIR/pobranie_danych.log
}

# Sprawdzenie, czy potrzebne programy sa zainstalowane:
for PROGRAM in prefetch fasterq-dump wget gzip
do
    if ! command -v $PROGRAM &> /dev/null
    then
        log "$PROGRAM nie jest zainstalowany. Prosze aktywowac srodowisko: conda activate sratools"
        exit 1
    fi
done

# Pobieranie danych sekwencjonowania z NCBI:
for SAMPLE in $SAMPLES
do
    #Pominiecie probki, jesli pliki juz istnieja
    if [ -s "$INPUT_DIR/${SAMPLE}_1.fastq.gz" ] && [ -s "$INPUT_DIR/${SAMPLE}_2.fastq.gz" ]; then
        log "Pliki $SAMPLE juz istnieja - pomijam."
        continue
    fi

    log "Pobieranie $SAMPLE z NCBI (prefetch)..."
    prefetch $SAMPLE --output-directory $INPUT_DIR

    log "Konwersja $SAMPLE do formatu FASTQ (fasterq-dump)..."
    (cd $INPUT_DIR && fasterq-dump --split-files $SAMPLE)

    log "Kompresja plikow FASTQ $SAMPLE (gzip)..."
    gzip -f $INPUT_DIR/${SAMPLE}_1.fastq $INPUT_DIR/${SAMPLE}_2.fastq

    # Usuniecie pliku .sra (niepotrzebny po konwersji):
    rm -rf $INPUT_DIR/$SAMPLE
done

# Pobieranie genomu referencyjnego oraz adnotacji z Ensembl:
log "Pobieranie genomu referencyjnego z Ensembl..."
wget -nc -q -P $REF_DIR $ENSEMBL_FASTA

log "Pobieranie adnotacji GTF z Ensembl..."
wget -nc -q -P $REF_DIR $ENSEMBL_GTF

log "Rozpakowywanie plikow referencyjnych..."
gzip -df $REF_DIR/*.gz

# Sprawdzenie, czy pliki referencyjne nie sa puste:
for FILE in $REF_DIR/Sars_cov_2.ASM985889v3.dna.toplevel.fa $REF_DIR/Sars_cov_2.ASM985889v3.101.gtf
do
    if [ ! -s "$FILE" ]; then
        log "Brak pliku lub plik pusty: $FILE"
        exit 1
    fi
done

log "Pobieranie zakonczone. Dane w katalogu $INPUT_DIR, referencje w katalogu $REF_DIR."
