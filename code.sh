#!/bin/bash
################## COMENÇA PIPELINE DE VERITAT ##################

# --- Configuració del LOG ---
LOG_FILE="pipeline_$(date +%Y%m%d_%H%M%S).log"

# Funció per escriure al log i a la pantalla simultàniament
log_msg() {
    echo "[$(date +'%Y-%m-%d %H:%M:%S')] $1" | tee -a "$LOG_FILE"
}

# --- Configuració de rutes i recursos ---
MAIN_DIR=$(pwd)
TEMP_TRIM="$MAIN_DIR/temp_trim" # carpeta temporal per als fitxers trimats, canviar segons necessitats
TEMP_KNEAD="$MAIN_DIR/temp_knead" # carpeta temporal per als fitxers processats amb KneadData, canviar segons necessitats
DB_KNEAD="/home/alexarredondo/Documents/Software/KneadData/HumanDB" 
TRIMMOMATIC="/home/alexarredondo/anaconda3/envs/kneaddata/bin/Trimmomatic-0.33"
FASTQC_RES="$MAIN_DIR/fastqc_results" # carpeta on es guardaran els resultats de FastQC, canviar segons necessitats
FASTQC_RES_POST="$MAIN_DIR/fastqc_results_post" # carpeta on es guardaran els resultats de FastQC després de tot el processament, canviar segons necessitats
MULTIQC_RES="$MAIN_DIR/multiqc_results" # carpeta on es guardaran els resultats de FastQC, canviar segons necessitats
MULTIQC_RES_POST="$MAIN_DIR/multiqc_report_post" # carpeta on es guardaran els resultats de MultiQC després de tot el processament, canviar segons necessitats
RIBODETECTOR_RES="$MAIN_DIR/outputs_ribo" # carpeta on es guardaran els resultats de Ribodetector, canviar segons necessitats
DB_METAPHLAN="/home/alexarredondo/Documents/Software/db_metaphlan" # carpeta on es troba la base de dades de MetaPhlAn, canviar segons necessitats
DB_METAPHLAN_OLD="/home/alexarredondo/Documents/Software/db_metaphlan_old" # carpeta on es troba la base de dades de MetaPhlAn, canviar segons necessitats
METAPHLAN_RES="$MAIN_DIR/metaphlan_res" # carpeta on es guardaran els resultats de MetaPhlAn, canviar segons necessitats
HUMANN_RES="$MAIN_DIR/humann3_res" # carpeta on es guardaran els resultats de Humann3, canviar segons necessitats
JOINED_FILES="$MAIN_DIR/joined_results" # carpeta on es guardaran els resultats finals de Humann3, canviar segons necessitats
THREADS=100

# Inicialització del fitxer log
echo "--- INICI DE LA PIPELINE: $(date) ---" > "$LOG_FILE"

# Carreguem conda
source ~/anaconda3/etc/profile.d/conda.sh

log_msg " "
log_msg "######################################################################"
log_msg "#                                                                    #"
log_msg "# Benvingudi a la pipeline de RNA-seq per a dades transcriptòmiques! #"
log_msg "# Realitzada per Indispensable, PhD                                  #"
log_msg "#                                                                    #"
log_msg "######################################################################"
log_msg " "
log_msg " "
log_msg "                                                            .*%@*.  .@+   "
log_msg "                                                          .*%@=#+    .@*  "
log_msg "                                                         -*%=  .+%.   .@+ "
log_msg "                                                       .+%+*-     #*:   @@"
log_msg "                                   .+@++%@#%%%*@#%#%%%@%*%=.:+++.  -@%   %"
log_msg "                               .=%*#%+##--*.:  .+=...==-=-+%@%@@%+#:.=%+  "
log_msg "                            +*#%=#+-%.    *=    +:  :-=        :+%:%@@@+#+"
log_msg "                         .*%#+%.    +#    =-.   :: -+.                . .-"
log_msg "                        **%+: *%    .#=   .*=  .+.=:: "                    
log_msg "                      :@#+.   .+@    :@.   :-   -==- "                     
log_msg "                    *-%* :+     *-    -@.  .+. ..*= "                      
log_msg "                  .*%*.   :##    +*    *+   =-.+#+"                        
log_msg "                 -%%+-+     -=    +%   .%:  +%*+ "                         
log_msg "@%@%@%###+#=... =*+:  :=.    :#.   ##   .%.-=+=."                          
log_msg "@%#%##%%%*##@%%@%@%#*+-.:=+   .=-   =# .-*=+-:"                            
log_msg "%*    :=:    ::%=::-=*####%##*++=-*##+==++::"                              
log_msg "@*:   .*-   :-#-            ..=======+.."                                  
log_msg " ##    #*  =-:."                                                           
log_msg " .@:   -%.#@@."                                                            
log_msg "  +%.   #+@- "                                                             
log_msg "  .@%  @@@+."                                                              
log_msg "   -@=%%%:"                                                                
log_msg " "
log_msg " "
log_msg " "
log_msg " "

# -------------------------------------------------------------------
# PREGUNTA INICIAL: FORMAT DELS ARXIUS
# -------------------------------------------------------------------
log_msg "Selecciona el format dels fitxers d'entrada:"
log_msg "  [1] fastq"
log_msg "  [2] fastq.gz"

while true; do
    read -rp "Introdueix 1 o 2: " FORMAT_OPTION
    case "$FORMAT_OPTION" in
        1)
            FILE_EXT="fastq"
            break
            ;;
        2)
            FILE_EXT="fastq.gz"
            break
            ;;
        *)
            log_msg "Opció no vàlida. Si us plau, escriu 1 per fastq o 2 per fastq.gz."
            ;;
    esac
done

log_msg "Format seleccionat: .$FILE_EXT"

shopt -s nullglob


# Comprovem que existeixin fitxers R1 amb aquesta extensió
R1_FILES=( *_1."$FILE_EXT" )

if [ ${#R1_FILES[@]} -eq 0 ]; then
    log_msg "ERROR: No s'han trobat fitxers amb patró *_1.$FILE_EXT al directori actual: $MAIN_DIR"
    exit 1
fi


log_msg " "
log_msg "### Comencem preparant un informe de qualitat amb FastQC i MultiQC...  ###"
log_msg " "

# Fem el FASTQC:
mkdir -p "$FASTQC_RES"
fastqc -t "$THREADS" *."$FILE_EXT" -o "$FASTQC_RES" >> "$LOG_FILE" 2>&1 

# Fem l'informe amb multiqc:
conda activate multiqc_env
mkdir -p "$MULTIQC_RES"
multiqc "$FASTQC_RES"/ -o "$MULTIQC_RES" -n "MultiQC_Report_pre-processing.html" >> "$LOG_FILE" 2>&1
conda deactivate

# --- BUCLE PRINCIPAL PER MOSTRA ---
for R1 in *_1."$FILE_EXT"; do 
    # Identifiquem la parella R2
    R2=${R1/_1.$FILE_EXT/_2.$FILE_EXT} 
    
    if [[ ! -f "$R2" ]]; then
        log_msg "ALERTA: No es troba la parella de $R1. Saltant mostra..."
        continue
    fi

    # Extraurem el nom de la mostra (ex: ESHE042)
    SAMPLE=$(basename "$R1" _1.$FILE_EXT)
    
    log_msg " "
    log_msg "========================================================================"
    log_msg " INICIANT PROCESSAMENT DE LA MOSTRA: $SAMPLE"
    log_msg "========================================================================"
    log_msg " "

    # 1. CUTADAPT (Trimatge)
    mkdir -p "$TEMP_TRIM/${SAMPLE}"
    conda activate cutadapt_env
    log_msg " "
    log_msg "### [$SAMPLE] Executant Cutadapt... ###"
    log_msg " "
    # -u 10 i -U 10 eliminen els primers 10 nucleòtids de R1 i R2, respectivament. -q 30,30 fa un trimatge de baixa qualitat a les lectures.
    # -o serveix per indicar el nom de sortida del fitxer trimat de R1, i -p per al fitxer trimat de R2. El paràmetre --cores=0 utilitza tots els nuclis disponibles.
    cutadapt -u 10 -U 10 -q 30,30 \
        -o "$TEMP_TRIM/${SAMPLE}/${SAMPLE}_1.trim.${FILE_EXT}" \
        -p "$TEMP_TRIM/${SAMPLE}/${SAMPLE}_2.trim.${FILE_EXT}" \
        "$R1" "$R2" --cores=0 --report=minimal >> "$LOG_FILE" 2>&1
    conda deactivate

    # 2. KNEADDATA (Eliminació d'ADN humà)
    mkdir -p "$TEMP_KNEAD/${SAMPLE}"
    conda activate kneaddata
    log_msg " "
    log_msg "### [$SAMPLE] Traiem les seqüències humanes amb KneadData... ###"
    log_msg " "
    # -i1 i -i2 indiquen els fitxers trimats de R1 i R2, respectivament.
    # -db és la base de dades de referència per a eliminar seqüències humanes. 
    # -o és el directori de sortida. 
    # --trimmomatic especifica la ruta a l'executable de Trimmomatic que KneadData utilitzarà internament.
    kneaddata -i1 "$TEMP_TRIM/${SAMPLE}/${SAMPLE}_1.trim.${FILE_EXT}" \
              -i2 "$TEMP_TRIM/${SAMPLE}/${SAMPLE}_2.trim.${FILE_EXT}" \
              -db "$DB_KNEAD" \
              -o "$TEMP_KNEAD/${SAMPLE}" \
              --threads "$THREADS" \
              --trimmomatic "$TRIMMOMATIC" >> "$LOG_FILE" 2>&1
    conda deactivate

    # 3. RIBODETECTOR (Eliminació d'RNA ribosomal)
    log_msg " "
    log_msg "### [$SAMPLE] Eliminem les seqüències ribosomals amb Ribodetector... ###"
    log_msg " "

    LEN=$(seqkit stats -T "$TEMP_KNEAD/${SAMPLE}/${SAMPLE}_1.trim_kneaddata_paired_1.fastq" \
  | awk '
    NR==1 {
      for (i=1; i<=NF; i++) if ($i=="avg_len") col=i
    }
    NR==2 {
      gsub(/,/,"",$col);
      print int($col+0.5)
    }')
    # A la variable LEN guardem la longitud mitjana dels reads, que Ribodetector necessita per funcionar correctament. La comanda seqkit stats calcula estadístiques sobre els fitxers de reads, i amb awk extraiem la longitud mitjana (avg_len) de la segona línia de la sortida.

    mkdir -p "$RIBODETECTOR_RES/"
    NONRRNA_R1="$RIBODETECTOR_RES/${SAMPLE}.nonrrna.1.fastq"
    NONRRNA_R2="$RIBODETECTOR_RES/${SAMPLE}.nonrrna.2.fastq"
    RRNA_R1="$RIBODETECTOR_RES/${SAMPLE}.rrna.1.fastq"
    RRNA_R2="$RIBODETECTOR_RES/${SAMPLE}.rrna.2.fastq"
    RIBODETECTOR_LOG="$RIBODETECTOR_RES/${SAMPLE}.ribodetector.log"
    
    conda activate ribodetector
    
    ribodetector_cpu -t 53 \
    -l "$LEN" \
    -i "$TEMP_KNEAD/${SAMPLE}/${SAMPLE}_1.trim_kneaddata_paired_1.fastq" "$TEMP_KNEAD/${SAMPLE}/${SAMPLE}_1.trim_kneaddata_paired_2.fastq" \
    -e rrna \
    -o "$NONRRNA_R1" "$NONRRNA_R2" \
    -r "$RRNA_R1" "$RRNA_R2" \
    --log "$RIBODETECTOR_RES/${SAMPLE}.ribodetector.log"
    # -l indica la longitud mitjana dels reads, que hem calculat amb seqkit stats. 
    # -i indica els fitxers d'entrada (els fitxers processats amb KneadData).
    # -e especifica que volem eliminar seqüències d'RNA ribosomal.
    # -o indica els fitxers de sortida per a les lectures no ribos
    # -r indica els fitxers de sortida per a les lectures ribosomals.
    conda deactivate
    rm -f -- "$RRNA_R1" "$RRNA_R2" # Eliminem les seqs classificades com a rRNA. 
    rm -rf "$TEMP_TRIM/${SAMPLE}" "$TEMP_KNEAD/${SAMPLE}"  # Eliminem els fitxers temporals per estalviar espai
done

# Ara mirem la qualitat dels reads ja processats:

log_msg " "
log_msg "### Generant informe de qualitat post-RiboDetector amb FastQC i MultiQC... ###"
log_msg " "

# Fem el FASTQC:
mkdir -p "$FASTQC_RES_POST"
NON_RRNA_FILES=( "$RIBODETECTOR_RES"/*.nonrrna.1.fastq "$RIBODETECTOR_RES"/*.nonrrna.2.fastq )
fastqc -t "$THREADS" "${NON_RRNA_FILES[@]}" -o "$FASTQC_RES_POST" >> "$LOG_FILE" 2>&1 

# Fem l'informe amb multiqc:
mkdir -p "$MULTIQC_RES_POST"
conda activate multiqc_env
multiqc "$FASTQC_RES_POST"/ -o "$MULTIQC_RES_POST" -n "MultiQC_Report_post-ribodetector.html" >> "$LOG_FILE" 2>&1
conda deactivate

# Passem a metaphlan i humann
for R1 in "$RIBODETECTOR_RES"/*.nonrrna.1.fastq; do
    SAMPLE=$(basename "$R1" .nonrrna.1.fastq)
    R2="$RIBODETECTOR_RES/${SAMPLE}.nonrrna.2.fastq"
    
    if [[ ! -f "$R2" ]]; then
        log_msg "ALERTA: No es troba la parella de $R1. Saltant mostra..."
        continue
    fi

    log_msg " "
    log_msg "### Iniciant MetaPhlAn per la mostra: $SAMPLE ###"
    log_msg " "
    mkdir -p "$METAPHLAN_RES/${SAMPLE}"
    conda activate metaphlan_env
    metaphlan "$R1","$R2" \
        --input_type fastq \
        -o "$METAPHLAN_RES/${SAMPLE}/profile.tsv" \
        --nproc "$THREADS" \
        --mapout "$METAPHLAN_RES/${SAMPLE}/bowtie2_output.bz2" \
        --sample_id "$SAMPLE" \
        -t rel_ab_w_read_stats \
        --db_dir "$DB_METAPHLAN_OLD" \
        -x mpa_vJun23_CHOCOPhlAnSGB_202403 >> "$LOG_FILE" 2>&1
        # a dia 08/05/2026, la base de dades de MetaPhlAn actualitzada no funciona amb Humann3
        # Per tant, utilitzar l'ordre la db metaphlan old en lloc de la normal.
    conda deactivate    

    # Passem a Humann3 per fer perfil funcional:
    log_msg " "
    log_msg "### Iniciant Humann3 per la mostra: $SAMPLE ###"
    log_msg " "
    HUMANN_SAMPLE_DIR="$HUMANN_RES/${SAMPLE}"
    COMBINED_FASTQ="$HUMANN_SAMPLE_DIR/combined.fastq"
    HUMANN_TEMP_DIR="$HUMANN_SAMPLE_DIR/combined_humann_temp"
    mkdir -p "$HUMANN_SAMPLE_DIR"
    
    conda activate humann_env
    
    # Humann3 necessita un únic fitxer d'entrada, així que combinem els dos fitxers de reads no ribosomals
    cat "$R1" "$R2" > "$COMBINED_FASTQ"
    # Per assegurar que humann utilitza la versió de diamond que toca, fer el PATH de la següent manera:
    export PATH="/home/alexarredondo/Documents/Software/diamond-2.1.25:$PATH"
    humann \
        --input "$COMBINED_FASTQ" \
        --output "$HUMANN_SAMPLE_DIR" \
        --threads 16 \
        --taxonomic-profile "$METAPHLAN_RES/${SAMPLE}/profile.tsv" \
        --diamond-options "--block-size 1 --index-chunks 4" >> "$LOG_FILE" 2>&1 # aquestes opcions baixen el consum de ram, cosa que ens cal al nostre servidor. Retocar segons necessitats. 
    # Borrem els arxius intermitjos per evitar que es vagi ocupant disc dur.
    rm -f -- "$COMBINED_FASTQ"
    rm -rf -- "$HUMANN_TEMP_DIR"
    conda deactivate   
done
log_msg " "
log_msg "### Totes les mostres analitzades, generem els arxius de humann3 derivats de l'anàlisi ... ###"
log_msg " "

conda activate humann_env

# Unim les taules de humann3 per a genefamílies, pathabundance i pathcoverage:
mkdir -p "$JOINED_FILES"
mkdir -p "$JOINED_FILES/temp"
for dir in "$HUMANN_RES"/*/; do
    cp "$dir"combined_genefamilies.tsv "$JOINED_FILES/temp/$(basename "$dir")_genefamilies.tsv"
    cp "$dir"combined_pathabundance.tsv "$JOINED_FILES/temp/$(basename "$dir")_pathabundance.tsv"
    cp "$dir"combined_pathcoverage.tsv "$JOINED_FILES/temp/$(basename "$dir")_pathcoverage.tsv"
done

humann_join_tables --input "$JOINED_FILES/temp/" \
    --output "$JOINED_FILES/genefamilies_joined.tsv" \
    --file_name genefamilies
humann_join_tables --input "$JOINED_FILES/temp/" \
    --output "$JOINED_FILES/pathabundance_joined.tsv" \
    --file_name pathabundance
humann_join_tables --input "$JOINED_FILES/temp/" \
    --output "$JOINED_FILES/pathcoverage_joined.tsv" \
    --file_name pathcoverage

# Separem les funcions de la taxonomia:
humann_split_stratified_table --input "$JOINED_FILES/genefamilies_joined.tsv" \
    --output "$JOINED_FILES"
humann_split_stratified_table --input "$JOINED_FILES/pathabundance_joined.tsv" \
    --output "$JOINED_FILES"
humann_split_stratified_table --input "$JOINED_FILES/pathcoverage_joined.tsv" \
    --output "$JOINED_FILES"

# Regrupem les genefamílies UniRef90 a altres ontologies funcionals:
# A KO:
humann_regroup_table --input "$JOINED_FILES/genefamilies_joined_unstratified.tsv" \
    --output "$JOINED_FILES/genefamilies_joined_unstratified_ko.tsv" \
    --groups uniref90_ko
humann_regroup_table --input "$JOINED_FILES/genefamilies_joined_stratified.tsv" \
    --output "$JOINED_FILES/genefamilies_joined_ko_stratified.tsv" \
    --groups uniref90_ko
# A EC:
humann_regroup_table --input "$JOINED_FILES/genefamilies_joined_unstratified.tsv" \
    --output "$JOINED_FILES/genefamilies_joined_unstratified_ec.tsv" \
    --groups uniref90_level4ec
humann_regroup_table --input "$JOINED_FILES/genefamilies_joined_stratified.tsv" \
    --output "$JOINED_FILES/genefamilies_joined_stratified_ec.tsv"\
    --groups uniref90_level4ec

# A GO:
humann_regroup_table --input "$JOINED_FILES/genefamilies_joined_unstratified.tsv" \
    --output "$JOINED_FILES/genefamilies_joined_unstratified_go.tsv" \
    --groups uniref90_go
humann_regroup_table --input "$JOINED_FILES/genefamilies_joined_stratified.tsv" \
    --output "$JOINED_FILES/genefamilies_joined_stratified_go.tsv" \
    --groups uniref90_go

# En el cas de GO, adjuntar els noms de les funcions:
humann_rename_table --input "$JOINED_FILES/genefamilies_joined_unstratified_go.tsv" \
    --output "$JOINED_FILES/genefamilies_joined_unstratified_go_renamed.tsv" \
    --names go
humann_rename_table --input "$JOINED_FILES/genefamilies_joined_stratified_go.tsv" \
    --output "$JOINED_FILES/genefamilies_joined_stratified_go_renamed.tsv" \
    --names go

# Normalitzem les taules de humann3 a CPM i relab:
humann_renorm_table --input "$JOINED_FILES/genefamilies_joined_unstratified.tsv" \
    --output "$JOINED_FILES/genefamilies_joined_unstratified_cpm.tsv" \
    --units cpm \
    --mode levelwise
humann_renorm_table --input "$JOINED_FILES/genefamilies_joined_stratified.tsv" \
    --output "$JOINED_FILES/genefamilies_joined_stratified_cpm.tsv" \
    --units cpm \
    --mode levelwise
humann_renorm_table --input "$JOINED_FILES/pathabundance_joined_unstratified.tsv" \
    --output "$JOINED_FILES/pathabundance_joined_unstratified_cpm.tsv" \
    --units cpm \
    --mode levelwise
humann_renorm_table --input "$JOINED_FILES/pathabundance_joined_stratified.tsv" \
    --output "$JOINED_FILES/pathabundance_joined_stratified_cpm.tsv" \
    --units cpm \
    --mode levelwise
humann_renorm_table --input "$JOINED_FILES/genefamilies_joined_ko_stratified.tsv" \
    --output "$JOINED_FILES/genefamilies_joined_ko_stratified_cpm.tsv" \
    --units cpm \
    --mode levelwise
humann_renorm_table --input "$JOINED_FILES/genefamilies_joined_unstratified_ko.tsv" \
    --output "$JOINED_FILES/genefamilies_joined_ko_unstratified_cpm.tsv" \
    --units cpm \
    --mode levelwise
humann_renorm_table --input "$JOINED_FILES/genefamilies_joined_stratified_ec.tsv" \
    --output "$JOINED_FILES/genefamilies_joined_ec_stratified_cpm.tsv" \
    --units cpm \
    --mode levelwise
humann_renorm_table --input "$JOINED_FILES/genefamilies_joined_unstratified_ec.tsv" \
    --output "$JOINED_FILES/genefamilies_joined_ec_unstratified_cpm.tsv" \
    --units cpm
humann_renorm_table --input "$JOINED_FILES/genefamilies_joined_stratified_go_renamed.tsv" \
    --output "$JOINED_FILES/genefamilies_joined_go_stratified_cpm.tsv" \
    --units cpm \
    --mode levelwise
humann_renorm_table --input "$JOINED_FILES/genefamilies_joined_unstratified_go_renamed.tsv" \
    --output "$JOINED_FILES/genefamilies_joined_go_unstratified_cpm.tsv" \
    --units cpm \
    --mode levelwise

humann_renorm_table --input "$JOINED_FILES/genefamilies_joined_unstratified.tsv" \
    --output "$JOINED_FILES/genefamilies_joined_unstratified_relab.tsv" \
    --units relab \
    --mode levelwise
humann_renorm_table --input "$JOINED_FILES/genefamilies_joined_stratified.tsv" \
    --output "$JOINED_FILES/genefamilies_joined_stratified_relab.tsv" \
    --units relab \
    --mode levelwise
humann_renorm_table --input "$JOINED_FILES/pathabundance_joined_unstratified.tsv" \
    --output "$JOINED_FILES/pathabundance_joined_unstratified_relab.tsv" \
    --units relab \
    --mode levelwise
humann_renorm_table --input "$JOINED_FILES/pathabundance_joined_stratified.tsv" \
    --output "$JOINED_FILES/pathabundance_joined_stratified_relab.tsv" \
    --units relab \
    --mode levelwise
humann_renorm_table --input "$JOINED_FILES/genefamilies_joined_ko_stratified.tsv" \
    --output "$JOINED_FILES/genefamilies_joined_ko_stratified_relab.tsv" \
    --units relab \
    --mode levelwise
humann_renorm_table --input "$JOINED_FILES/genefamilies_joined_unstratified_ko.tsv" \
    --output "$JOINED_FILES/genefamilies_joined_ko_unstratified_relab.tsv" \
    --units relab \
    --mode levelwise
humann_renorm_table --input "$JOINED_FILES/genefamilies_joined_stratified_ec.tsv" \
    --output "$JOINED_FILES/genefamilies_joined_ec_stratified_relab.tsv" \
    --units relab \
    --mode levelwise
humann_renorm_table --input "$JOINED_FILES/genefamilies_joined_unstratified_ec.tsv" \
    --output "$JOINED_FILES/genefamilies_joined_ec_unstratified_relab.tsv" \
    --units relab \
    --mode levelwise
humann_renorm_table --input "$JOINED_FILES/genefamilies_joined_stratified_go_renamed.tsv" \
    --output "$JOINED_FILES/genefamilies_joined_go_stratified_relab.tsv" \
    --units relab \
    --mode levelwise
humann_renorm_table --input "$JOINED_FILES/genefamilies_joined_unstratified_go_renamed.tsv" \
    --output "$JOINED_FILES/genefamilies_joined_go_unstratified_relab.tsv" \
    --units relab \
    --mode levelwise
conda deactivate

log_msg " "
log_msg "### Arxius post-humann3 generats, els trobaràs a $JOINED_FILES ###"
log_msg " "

log_msg " "
log_msg "### Tot fet! Revisa el fitxer $LOG_FILE per a detalls del procés. ###"
log_msg " "






