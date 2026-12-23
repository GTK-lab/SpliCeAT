import os

def stringtie_strandedness(strandedness=config["experiment"]["strandedness"]):
	val = str(strandedness).lower()
	lookup = {
		"yes": "--fr",
		"forward": "--fr",
		"fr": "--fr",
		"rf": "--rf",
		"reverse": "--rf",
		"none" : " ",
		"no" : " ",
		"unstranded": " ",
	}
	return lookup.get(val, " ")

rule stringtie_assembly:
	input:
		get_bam,
		gtf=gtf_file_path(filtered=True,gz=False) #.gtf
	output:
		os.path.join(ST_DIR,"{sample}_ref_guided_assembly.gtf")
	params:
		juncs=config["stringtie"]["min_juncs"],
		strand=stringtie_strandedness()
	conda:
		"../../../../envs/stringtie.yaml"
	log:
		"logs/stringtie/{sample}_stringtie_assembly.log"
	threads:
		config["stringtie"]["threads"]
	shell:
		"""
		stringtie {input} -G {input.gtf} -o {output} -j {params.juncs} -p {threads} {params.strand} -v 2>&1 | tee {log}.raw | {{ grep --line-buffered -Ei "warning|error|critical|invalid|fail" > {log} || [ $? -eq 1 ]; }}
		[ "$(tail -c 1 {output} | wc -l)" -eq 1 ] || {{ echo "Error: {output} is incomplete: its last line is cut off. Is the disk full?" | tee -a {log} >&2; exit 1; }}
		"""
	#verbose mode + filter to catch warnings to primary log file.
	#grep exits 1 when nothing matches, which is fine; any other failure stops the rule
	#StringTie exits 0 when the disk fills up while it writes the GTF, hence the check of the last line

rule stringtie_merge:
	input:
		expand(os.path.join(ST_DIR,"{sample}_ref_guided_assembly.gtf"), sample=SAMPLES),
		ref_gtf=gtf_file_path(filtered=True,gz=False) #.gtf
	output:
		os.path.join(ST_DIR,"stringtie_assembly.gtf")
	threads:
		config["stringtie"]["threads"]
	conda:
		"../../../../envs/stringtie.yaml"
	log:
		"logs/stringtie/stringtie_merge.log"
	shell:
		"""
		stringtie --merge {input} -G {input.ref_gtf} -i -o {output} -p {threads} -v 2>&1 | tee {log}.raw | {{ grep --line-buffered -Ei "warning|error|critical|invalid|fail" > {log} || [ $? -eq 1 ]; }}
		[ "$(tail -c 1 {output} | wc -l)" -eq 1 ] || {{ echo "Error: {output} is incomplete: its last line is cut off. Is the disk full?" | tee -a {log} >&2; exit 1; }}
		"""
	#verbose mode + filter to catch warnings to primary log file.
	#grep exits 1 when nothing matches, which is fine; any other failure stops the rule
	#StringTie exits 0 when the disk fills up while it writes the GTF, hence the check of the last line
