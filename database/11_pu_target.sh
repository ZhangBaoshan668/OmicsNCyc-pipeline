gene=$1
#bact-ann  metadata.txt  annotation_wf
cat mapping_file.txt|cut -f1 |xargs -I {} echo cp /project/wujp/zbs/nitrogen_gene_pipline/pure_ref_seq_pipine/raw_seq/nxrAB_pure_seq_ref/data_analysis/annotation/kegg/annotation/{}.kegg.txt /project/wujp/zbs/nitrogen_gene_pipline/pure_ref_seq_pipine/raw_seq/nxrAB_pure_seq_ref >cp_id.sh
sh cp_id.sh

cat mapping_file.txt|cut -f1 |xargs -I {} echo cp /project/wujp/zbs/nitrogen_gene_pipline/pure_ref_seq_pipine/raw_seq/nxrAB_pure_seq_ref/data_analysis/annotation/prokka/annotation/{}/{}.faa /project/wujp/zbs/nitrogen_gene_pipline/pure_ref_seq_pipine/raw_seq/nxrAB_pure_seq_ref >cp_faa.sh

sh cp_faa.sh

cat mapping_file.txt|cut -f1 |xargs -I {} echo  cat {}.kegg.txt\|grep $gene \|cut \-f1 \> $gene\_{}_id.txt >$gene\_id.sh
sh $gene\_id.sh

cat mapping_file.txt|cut -f1 |xargs -I {}  echo /biostack/tools/fastx_utils/seqtk-1.3/seqtk subseq {}.faa $gene\_{}_id.txt \> $gene\_{}_target.fa >$gene\_target.sh
sh $gene\_target.sh

cat tax.txt | perl -alne 'print "hao_$F[8]_target.fa\td_$F[6];p_$F[5];c_$F[4];o_$F[3];f_$F[2];g_$F[1];s_$F[0]"' > duingying.txt

while read -r file species; do   sed -i "s/^>.*/>$species/" "$file"; done < duingying.txt

cat $gene*target.fa >$gene\_all_target.fa

/biostack/tools/alignment/cd-hit-4.8.1/cd-hit -i $gene\_all_target.fa -o $gene\_all_target_noredu_ref.fa -c 1.0
