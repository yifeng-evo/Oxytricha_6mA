import os
import pandas as pd
import os.path
import sys

i=1
MIC_limited_intermediate=[] # not output for now

def check_alignment(start,end,df_contig):
    coverage="NA"
    if start in df_contig['pos'].values and end in df_contig['pos'].values:
        df_region=df_contig.loc[(df_contig['pos'] <=end+15) & (df_contig['pos']>=start-15)]
        if df_region.shape[0]==end-start+31: # cover the the 30bp window plus pointer region 
            tot_mis=df_region['mismatches'].sum()
            tot_del=df_region['deletions'].sum()
            tot_ins=df_region['insertions'].sum()
            tot_reads_all=df_region['reads_all'].sum()
            if tot_mis<=5 and tot_del==0 and tot_ins==0 and tot_reads_all==end-start+31:#there cannot be insertion or deletion since pysamstats does not provide info of insertion length or overlapped supp alignment
                coverage=1
            else:
                coverage=0
        else:
            coverage=0 
    return coverage
    
    
while i<=int(sys.argv[1]): # double check the number
    MAC_f="./mapped_sorted_aligned_intermediate_36h_WT_"+sys.argv[2]+"_ccs_310MIC/pysamstats/ccs%d.310MAC.pysamstats" % i
    MIC_f="./mapped_sorted_aligned_intermediate_36h_WT_"+sys.argv[2]+"_ccs_310MIC/pysamstats/ccs%d.310MIC.pysamstats" % i
    if os.path.getsize(MAC_f)==161:  # only header
        MIC_limited_intermediate.append(i)
    else:
        df=pd.read_csv(MIC_f, sep="\t") # read MIC first
        contig_ls=df['chrom'].unique().tolist() # change from numpy array to list
        count={} # be careful with count position, this is wrong
        for MIC in contig_ls:
            if os.path.isfile("./sdrap_cdhit_oxytri_01042023/group_pointers/"+MIC+"_grouped_pointers.txt"): 
                f=open("./sdrap_cdhit_oxytri_01042023/group_pointers/"+MIC+"_grouped_pointers.txt","r")# double check file name
                df_MIC=df.loc[df['chrom'] == MIC]
                for line in f:
                    MIC_ptr1=line.split("\t")[0]
                    MIC_ptr2=line.split("\t")[1]
                    MAC_ptr=line[:-1].split("\t")[2]
                    ptr_s=int(MIC_ptr1.split("_")[1])#check 0 based or 1 based
                    ptr_e=int(MIC_ptr1.split("_")[2])
                    cov=check_alignment(ptr_s,ptr_e, df_MIC)
                    count_MIC_ptr1=cov
                    MIC_ptr_alt_s=int(MIC_ptr2.split("_")[1]) 
                    MIC_ptr_alt_e=int(MIC_ptr2.split("_")[2])
                    count_MIC_ptr2=check_alignment(MIC_ptr_alt_s,MIC_ptr_alt_e, df_MIC)
                    MAC=MAC_ptr.split("_")[0]
                    df_2=pd.read_csv(MAC_f, sep="\t")
                    df_MAC=df_2.loc[df_2['chrom'] == MAC]
                    if df_MAC.shape[0]!=0:
                        MAC_s=int(MAC_ptr.split("_")[1])
                        MAC_e=int(MAC_ptr.split("_")[2])
                        count_MAC_ptr=check_alignment(MAC_s,MAC_e, df_MAC)
                    else:
                        count_MAC_ptr="NA"
                    pointer_info=MIC_ptr1+"|"+MIC_ptr2+"|"+MAC_ptr
                    count[pointer_info]=[count_MIC_ptr1,count_MIC_ptr2,count_MAC_ptr]
                
                f.close()
                    
                                 
        output=open("./mapped_sorted_aligned_intermediate_36h_WT_"+sys.argv[2]+"_ccs_310MIC/pointer_coverage/ccs"+str(i)+".pointer_coverage.txt","w")            
        for pointer in count:  
            if count[pointer]!=["NA","NA","NA"]:
                other=0
                if count[pointer][2]==1:
                    if count[pointer][0]==1 or count[pointer][1]==1:
                        print ("error"+"_"+str(i)+"_"+pointer)
                elif 1 not in count[pointer]:
                    other=1
                output.write(pointer+"\t"+str(count[pointer][0])+"\t"+str(count[pointer][1])+"\t"+str(count[pointer][2])+"\t"+str(other)+"\n")
        output.close()
                
                        
    i=i+1

print ("MIC_limited_intermediates:"+str(len(MIC_limited_intermediate)))
