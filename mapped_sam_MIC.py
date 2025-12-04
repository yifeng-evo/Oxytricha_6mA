import sys
import re
sam=open(sys.argv[1],"r")
output=open("mapped_"+sys.argv[1],"w")
mapped_list=open("mapped_zmw_"+sys.argv[1],"w")
def parse_CIGAR(CIGAR,SEQ):

    # matchM = re.findall(r'(\d+)=', CIGAR)
    # intlistM = [int(x) for x in matchM]
    # sumM=sum(intlistM)

    matchD = re.findall(r'(\d+)D', CIGAR)
    intlistD = [int(x) for x in matchD]
    sumD=sum(intlistD)
    if intlistD==[]:
        max_D=0
        sumD=0
    else:
        max_D=max(intlistD)
    
    matchI = re.findall(r'(\d+)I', CIGAR)
    intlistI = [int(x) for x in matchI]
    sumI=sum(intlistI)
    if intlistI==[]:
        max_I=0
        sumI=0
    else:
        max_I=max(intlistI)


    soft_clip_5=0
    soft_clip_3=0
    hard_clip_5=0
    hard_clip_3=0
    if "S" in CIGAR:
        if CIGAR.count("S")==1:
            if CIGAR.split("S")[0].isdigit()==True: #soft clip at 5' end
                soft_clip_5=int(CIGAR.split("S")[0])
            else:
                soft_clip_3=int(re.findall(r'(\d+)S', CIGAR)[0])
        elif CIGAR.count("S")==2:
            soft_clip_5=int(re.findall(r'(\d+)S', CIGAR)[0])
            soft_clip_3=int(re.findall(r'(\d+)S', CIGAR)[1])

    if "H" in CIGAR:
        if CIGAR.count("H")==1:
            if CIGAR.split("H")[0].isdigit()==True: #soft clip at 5' end
                hard_clip_5=int(CIGAR.split("H")[0])
            else:
                hard_clip_3=int(re.findall(r'(\d+)H', CIGAR)[0])
        elif CIGAR.count("H")==2:
            hard_clip_5=int(re.findall(r'(\d+)H', CIGAR)[0])
            hard_clip_3=int(re.findall(r'(\d+)H', CIGAR)[1])
    
    clip_3=soft_clip_3+hard_clip_3
    clip_5=hard_clip_5+soft_clip_5

    if clip_3 <100 and clip_5<100 and max_I<30 and max_D<30 and sumD<50 and sumI<50:
        return True
#    elif re.search(r"C{3,5}A{3,5}C{3,5}",SEQ[:30]) and re.search(r"G{3,5}T{3,5}G{3,5}",SEQ[-30:]) and clip_3<200 and clip_5<200 and sumD<100 and sumI<100:
#        return True
    else:
        return False


    
for line in sam:
    if "@" == line[0]:
        output.write(line)
    else:
        if "SA:Z:" in line: #not end-to-end alignment
            pass
        else:
            ccs=line.split("\t")[0]
            cigar=line.split("\t")[5]
            seq=line.split("\t")[9]#double check
            if parse_CIGAR(cigar,seq):
                output.write(line)
                mapped_list.write(ccs.split("/")[1]+"\n")

sam.close()
output.close()
mapped_list.close()



