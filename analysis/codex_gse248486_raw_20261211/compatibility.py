"""Non-biological CLI checks; these controls are never included in GEO analysis."""
import pathlib,subprocess,json
import pysam
p=pathlib.Path('compatibility_nonbiological');p.mkdir(exist_ok=True)
for mate in [1,2]:
    with open(p/f'mate{mate}.fq','w')as f:
        for i in range(2):f.write(f'@SYNTHETIC_CONTROL_{i}/{mate}\n'+('ACGT'*25)+'\n+\n'+('I'*100)+'\n')
cmd=['fastp','-i',str(p/'mate1.fq'),'-I',str(p/'mate2.fq'),'--disable_adapter_trimming','--disable_quality_filtering','--disable_length_filtering','--thread','2','--json',str(p/'fastp.json'),'--html',str(p/'fastp.html')]
subprocess.run(cmd,check=True)
x=json.load(open(p/'fastp.json'));assert x['summary']['before_filtering']['total_reads']==4 and x['summary']['before_filtering']['total_bases']==400
h=subprocess.run(['salmon','quant','--help-reads'],capture_output=True,text=True);text=h.stdout+h.stderr
(p/'salmon_help.txt').write_text(text)
for flag in ['--numBootstraps','--validateMappings','--seqBias','--gcBias']:assert flag in text,flag
print('NON_BIOLOGICAL_COMPATIBILITY_PASSED: fastp QC-only paired mode; Salmon required flags; pysam import.')
