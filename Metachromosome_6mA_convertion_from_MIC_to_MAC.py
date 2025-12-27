#!/usr/bin/env python
# coding: utf-8


# converting MIC m6A to MAC positions


from Bio import SeqIO
from Bio import pairwise2
m6A_gff=open("sorted_cov20_qv20_6mA_intermediate_48h_WT_310MIC.gff","r")
prec_mds=open("./Primary_sdrap_oxy_mac2020_10082021_prec_intervals.bed","r")
output=open("v2.0_sorted_cov20_qv20_6mA_intermediate_48h_WT_310MIC.gff","w")
output2=open("v2.0_error_sorted_cov20_qv20_6mA_intermediate_48h_WT_310MIC.gff","w")
MAC_genome=open("O_trifallax_2020.assembly.fasta","r")
MIC_genome=open("Oxytricha_trifallax_micronuclear_assembly.fasta","r")

def reverse(seq):
    comp_seq=""
    for i in seq:
        if i=="A":
            comp_seq="T"+comp_seq
        if i=="T":
            comp_seq="A"+comp_seq
        if i=="G":
            comp_seq="C"+comp_seq
        if i=="C":
            comp_seq="G"+comp_seq
    return comp_seq

def check_position (MAC_mds,MIC_mds,MIC_m6a_ls,MIC_mds_s,MIC_mds_e): # MIC mds in original orientation
    alignments = pairwise2.align.globalmx(MIC_mds,MAC_mds,1,0.5)
    MIC_align=alignments[0].seqA
    MAC_align=alignments[0].seqB
    count=0
    i=0
    index=0
    MAC_index_ls=[]
    while i <len(MIC_align):
        if MIC_align[i] in ["A","G","C","T"]:
            count=count+1
            if count+MIC_mds_s-1 in MIC_m6a_ls:
                index=i
                if MAC_align[index]=="-" or MAC_align[index]=="C" or MAC_align[index]=="G":
                    MAC_index_ls.append(-1)#meaning a mismatch or error
                else:
                    MAC_index=index-MAC_align[0:index+1].count("-")
                    MAC_index_ls.append(MAC_index)
        i=i+1 

    return MAC_index_ls


seq_dic={}
for record in SeqIO.parse(MAC_genome,"fasta"):
    seq_dic[record.id]=str(record.seq)
    
MIC_seq_dic={}
for record in SeqIO.parse(MIC_genome,"fasta"):
    MIC_seq_dic[record.id]=str(record.seq)
    

m6A_MIC_dic={}
for line in m6A_gff:
    if line[0]!="#": 
        MIC=line.split('\t')[0]
        pos=int(line.split('\t')[3])
        if MIC not in m6A_MIC_dic:
            m6A_MIC_dic[MIC]=[pos]
        else:
            m6A_MIC_dic[MIC].append(pos)

              
for line in prec_mds:
    MIC=line.split('\t')[0]
    if MIC in m6A_MIC_dic:
        mds_s=int(line.split('\t')[1])
        mds_e=int(line.split('\t')[2])
        MAC_info=line.split('\t')[3]
        MAC=MAC_info.split("_")[2]
        MAC_mds_s=int(MAC_info.split("_")[3])
        MAC_mds_e=int(MAC_info.split("_")[4])
        ori=line.split('\t')[5]
        MAC_mds=seq_dic[MAC][MAC_mds_s-1:MAC_mds_e]
        MIC_mds=MIC_seq_dic[MIC][mds_s-1:mds_e]
        if ori=="-":
            MAC_mds=reverse(MAC_mds) #MAC mds is reversed, not MIC MDS
        if MAC_mds==MIC_mds:
            for m6A_pos in m6A_MIC_dic[MIC]:
                if mds_s<=m6A_pos<=mds_e:
                    if ori=="+":
                        MAC_m6A_pos=m6A_pos-mds_s+MAC_mds_s
                    else:
                        MAC_m6A_pos=MAC_mds_e-m6A_pos+mds_s
                    
                    if seq_dic[MAC][MAC_m6A_pos-1]=="A":
                        output.write("%s\tconvert_MIC_to_MAC\tm6A\t%d\t%d\t+\t.\t.\tMIC=%s_%s;color=#FF1700;MDS_match=perfect\n" % (MAC,MAC_m6A_pos,MAC_m6A_pos,MIC,m6A_pos))
                    elif seq_dic[MAC][MAC_m6A_pos-1]=="T":
                        output.write("%s\tconvert_MIC_to_MAC\tm6A\t%d\t%d\t-\t.\t.\tMIC=%s_%s;color=#3441B7;MDS_match=perfect\n" % (MAC,MAC_m6A_pos,MAC_m6A_pos,MIC,m6A_pos))
        else: #mismatch in the mds
            MIC_m6A_ls=[]
            for m6A_pos in m6A_MIC_dic[MIC]:
                if mds_s<=m6A_pos<=mds_e:
                    MIC_m6A_ls.append(m6A_pos) 
            if len(MIC_m6A_ls)>0:
                MAC_pos_adj=check_position(MAC_mds,MIC_mds,MIC_m6A_ls,mds_s,mds_e) #0_based
                if ori=="+":
                    i=0
                    while i <len(MAC_pos_adj):
                        if MAC_pos_adj[i]==-1:
                            output2.write(str(MIC_m6A_ls[i])+"\t"+line)
                        else:
                            MAC_m6A_pos=MAC_pos_adj[i]+MAC_mds_s
                            MIC_m6A_pos=MIC_m6A_ls[i]
                            if seq_dic[MAC][MAC_m6A_pos-1]=="A":
                                output.write("%s\tconvert_MIC_to_MAC\tm6A\t%d\t%d\t+\t.\t.\tMIC=%s_%s;color=#FF1700;MDS_match=adjust+\n" % (MAC,MAC_m6A_pos,MAC_m6A_pos,MIC,MIC_m6A_pos))
                            elif seq_dic[MAC][MAC_m6A_pos-1]=="T":
                                output.write("%s\tconvert_MIC_to_MAC\tm6A\t%d\t%d\t-\t.\t.\tMIC=%s_%s;color=#3441B7;MDS_match=adjust+\n" % (MAC,MAC_m6A_pos,MAC_m6A_pos,MIC,MIC_m6A_pos))
                        i=i+1
                else:
                    MDS_length=MAC_mds_e-MAC_mds_s+1
                    i=0
                    while i <len(MAC_pos_adj):
                        if MAC_pos_adj[i]==-1:
                            output2.write(str(MIC_m6A_ls[i])+"\t"+line)
                        else:
                            MAC_m6A_pos=MDS_length-MAC_pos_adj[i]+MAC_mds_s-1
                            MIC_m6A_pos=MIC_m6A_ls[i]
                            if seq_dic[MAC][MAC_m6A_pos-1]=="A":
                                output.write("%s\tconvert_MIC_to_MAC\tm6A\t%d\t%d\t+\t.\t.\tMIC=%s_%s;color=#FF1700;MDS_match=adjust-\n" % (MAC,MAC_m6A_pos,MAC_m6A_pos,MIC,MIC_m6A_pos))
                            elif seq_dic[MAC][MAC_m6A_pos-1]=="T":
                                output.write("%s\tconvert_MIC_to_MAC\tm6A\t%d\t%d\t-\t.\t.\tMIC=%s_%s;color=#3441B7;MDS_match=adjust-\n" % (MAC,MAC_m6A_pos,MAC_m6A_pos,MIC,MIC_m6A_pos))
                        i=i+1

            
m6A_gff.close()
MAC_genome.close()
prec_mds.close()
output.close()
MIC_genome.close()
output2.close()





