
#提取最长转录本
agat_sp_keep_longest_isoform.pl --gff input.gff -o output.gff

#提取蛋白序列
gffread -F -y proteins.faa -g Homo_sapiens.GRCh38.dna.primary_assembly.fa Homo_sapiens.GRCh38.116.gtf

#输出简单名称
awk '
/^>/ {
    gn = ""; gid = "";
    match($0, /gene_name=([^;]+)/, name_arr);
    match($0, /gene_id=([^;]+)/, id_arr);
    gn = name_arr[1];
    gid = id_arr[1];
    if(gn != ""){
        print ">" gn "_" gid
    }else{
        print ">" gid
    }
    next;
}
1
' raw_protein.faa > output_geneName_geneID.faa

#查看是否有重复行
awk '/^>/{print $1}' protein.faa | sort | uniq -d

#删除基因名重复序列（全部删除），脚本实现

#删除序列行的非法字符"."
awk '
# 以 > 开头的标题行，直接原样输出不修改
/^>/ {print $0; next}
# 序列行：全局替换删除所有小数点
{gsub(/\./, ""); print}
' input.fa > clean_no_dot.fa


