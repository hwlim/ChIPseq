## Default values to main compatibility with previously precessed data
if 'Homer_tbp' not in locals():
	Homer_tbp=1

if 'downsampleDir' not in locals():
	downsampleDir="1.2.Align.downSample"

if 'doDedup' not in locals():
	doDedup=False

if 'dedupDir' not in locals():
	dedupDir="1.3.Align.dedup"

if 'bigWigDir_avg' not in locals():
	bigWigDir_avg="3.1.bigWig_avg"

if 'robustFragLen' not in locals():
	robustFragLen=False

if 'downSampleN' not in locals():
	downSampleN = 0

## For Snakefiles created before meme_db was introduced
if 'meme_db' not in locals():
	meme_db = os.path.expanduser("~/bin/LimLabBase/Motif/MEME_DB/Merged_By_Lim.meme")


def get_downsample_depth(wildcards):
	'''
	Get down sampling depth
	Default value is from 'downSampleN
	If 'DownSample' column exists in sample.tsv file, it has priority
	'''
	n = downSampleN
	#if downSampleN > 0:
	#	n = downSampleN

	if "DownSample" in samples:
		tmp = samples.DownSample[samples.Name == wildcards.sampleName].tolist()[0]
		if tmp > 0:
			n = tmp
	
	if isinstance(n, int) and n >= 0:
		return n
	else:
		raise RuntimeError('Invalid down sampling depth: %s' % n)


## Note: downsampling is done in read-level not fragment level
## Plan: option to select read vs fragment level downsampling
## Plan: down sampling after chromosome filtering by chrRegex. Currently all the chromosomes are considerd for downsampling, and then random chromosomes are discarded downstream.
rule downsample_bam:
	input:
		alignDir + "/{sampleName}/align.bam"
	output:
		downsampleDir + "/{sampleName}/align.bam"
	params:
		depth = get_downsample_depth
	message:
		"Downsampling... [{wildcards.sampleName}]"
	shell:
		"""
		module purge
		module load ChIPseq/1.0
		bamDownsample.sh -n {params.depth} {input} > {output}
		"""


def get_align_bam_for_dedup(wildcards):
	# return ordered [ctrl , target] list.
	n = get_downsample_depth(wildcards)
	#if "DownSample" in samples and samples.DownSample[samples.Name == wildcards.sampleName].tolist()[0] > 0:
	if n > 0:
		return downsampleDir + "/{sampleName}/align.bam"
	else:
		return alignDir + "/{sampleName}/align.bam"

## NOTE: Assuming paired-end deduplication
## PLAN: Need to address single-end deduplication
rule dedup_align:
	input:
		get_align_bam_for_dedup
	output:
		bam = dedupDir + "/{sampleName}/align.bam",
		bai = dedupDir + "/{sampleName}/align.bam.bai"
	message:
		"Deduplicating... [{wildcards.sampleName}]"
	params:
		memory = "%dG" % ( cluster["dedup_align"]["memory"]/1000 - 2 )
	shell:
		"""
		module purge
		module load ChIPseq/1.0
		ngs.dedupBam.sh -m {params.memory} -o {output.bam} -r {input}
		samtools index {output.bam}
		"""



def get_align_bam_for_tagdir(wildcards):
	# return ordered [ctrl , target] list.
	downDepth=get_downsample_depth(wildcards)
	if doDedup:
		srcDir = dedupDir
	else:
		#if "DownSample" in samples and samples.DownSample[samples.Name == wildcards.sampleName].tolist()[0] > 0:
		if downDepth > 0:
			srcDir = downsampleDir
		else:
			srcDir = alignDir	
	return srcDir + "/{sampleName}/align.bam"

rule make_tagdir:
	input:
		get_align_bam_for_tagdir
	output:
		directory(sampleDir + "/{sampleName}/TSV")
	params:
		name = "{sampleName}",
		optStr = "-r" if robustFragLen else ""
	message:
		"Making Homer tag directory... [{wildcards.sampleName}]"
	shell:
		"""
		module purge
		module load ChIPseq/1.0
		ngs.alignToTagDir.sh -o {output} -t {Homer_tbp} -c {chrRegexTarget} {params.optStr} {input}
		drawHomerAutoCorr.r -t {params.name} -o {output}/Autocorrelation.png {output}
		echo "{params.name}" > {sampleDir}/{wildcards.sampleName}/info.txt
		"""
#		mypipe.makeTagDir.sh -o {params.desDir} -n {params.name} -t {Homer_tbp} -c {chrRegexTarget} {input}


rule make_fragment:
	input:
		bam = get_align_bam_for_tagdir,
		bai = lambda wildcards: get_align_bam_for_tagdir(wildcards) + ".bai"
	output:
		sampleDir + "/{sampleName}/fragment.bed.gz"
	message:
		"Making fragment bed files... [{wildcards.sampleName}]"
	shell:
		"""
		module purge
		module load ChIPseq/1.0
		ngs.bamToFragment.py -c "{chrRegexAll}" -f 0x2 -F 0x400 {input.bam} | sort -S 8G -k1,1 -k2,2n -k3,3n | gzip > {output}
		"""


## Draw a plot of fragment length distribution
## Automatically consider targer chromosomes only starting with "chr" excluding others such as "DM-chr"
rule get_fragLenHist:
	input:
		sampleDir + "/{sampleName}/fragment.bed.gz"
	output:
		txt = sampleDir + "/{sampleName}/QC/fragLen.txt",
		png = sampleDir + "/{sampleName}/QC/fragLen.png"
	message:
		"Checking fragment length... [{wildcards.sampleName}]"
	params:
		outPrefix = lambda wildcards, output: __import__("re").sub(".txt$","", output[0])
	shell:
		"""
		module purge
		module load ChIPseq/1.0
		ngs.fragLenHist.r -o {params.outPrefix} -n {wildcards.sampleName} {input}
		"""


def get_ctrl_name(sampleName):
	ctrlName = samples.Ctrl[samples.Name == sampleName]
	assert( len(ctrlName) == 1 )
	ctrlName = ctrlName.tolist()[0]
	return ctrlName

def get_peakcall_input(sampleName):
	ctrlName = get_ctrl_name(sampleName)
	if ctrlName.upper() == "NULL":
		return [ sampleDir + "/" + sampleName + "/TSV" ]
	else:
		return [ sampleDir + "/" + ctrlName + "/TSV", sampleDir + "/" + sampleName + "/TSV" ]

def get_peakcall_opt(sampleName):
	if "PeakOpt" not in samples:
		return ""
	else:
		optStr = samples.PeakOpt[samples.Name == sampleName]
		assert( len(optStr) == 1 )
		optStr = optStr.tolist()[0]
		if optStr == "NULL":
			return ""
		else:
			return optStr

## NOTE: "-tbp 0" is implicitly set within chip.peakCallFactor.sh
## Peak size is fixed as 200bp
rule call_peak_factor:
	input:
		lambda wildcards: get_peakcall_input(wildcards.sampleName)
		#chip = sampleDir + "/{sampleName}/TSV",
		#ctrl = lambda wildcards: get_input_tagdir(wildcards.sampleName)
	output:
		sampleDir + "/{sampleName}/HomerPeak.factor/peak.exBL.1rpm.bed"
	message:
		"Calling TF peaks... [{wildcards.sampleName}]"
	params:
		desDir = sampleDir + "/{sampleName}",
		mask = peak_mask,
		optStr = lambda wildcards, input:( "\"-size 200 " + get_peakcall_opt(wildcards.sampleName) + "\"" + " -i" ) if len(input)>1 else "\"-size 200 " + get_peakcall_opt(wildcards.sampleName) + "\""
	shell:
		"""
		module purge
		module load ChIPseq/1.0
		chip.peakCallFactor.sh -o {params.desDir}/HomerPeak.factor/peak -m {params.mask} -s {params.optStr} {input}
		"""


## NOTE: "-tbp 0" is implicitly set within chip.peakCallHistone.sh 
rule call_peak_histone:
	input:
		lambda wildcards: get_peakcall_input(wildcards.sampleName)
		#chip = sampleDir + "/{sampleName}/TSV",
		#ctrl = lambda wildcards: get_input_tagdir(wildcards.sampleName)
	output:
		sampleDir + "/{sampleName}/HomerPeak.histone/peak.exBL.bed"
	message:
		"Peak Calling... [{wildcards.sampleName}]"
	params:
		desDir = sampleDir + "/{sampleName}",
		mask = peak_mask,
		optStr = lambda wildcards, input:( "\"" + get_peakcall_opt(wildcards.sampleName) + "\"" + " -i" ) if len(input)>1 else "\"" + get_peakcall_opt(wildcards.sampleName) + "\""
	shell:
		"""
		module purge
		module load ChIPseq/1.0
		chip.peakCallHistone.sh -o {params.desDir}/HomerPeak.histone/peak -m {params.mask} -s {params.optStr} {input}
		"""


rule run_homer_motif:
	input:
		sampleDir + "/{sampleName}/HomerPeak.factor/peak.exBL.1rpm.bed"
	output:
		sampleDir + "/{sampleName}/Motif/Homer.all/homerResults.html"
	message:
		"Running Homer motif search... [{wildcards.sampleName}]"
	shell:
		"""
		module purge
		module load Motif/1.0

		n_loci=`cat {input} | wc -l`
		if [ $n_loci -eq 0 ];then
			echo -e "Warning: no peak found, creating empty file"
			touch {output}
			exit 0
		fi

		runHomerMotifSingle.sh -g {genome} -s 200 -p 4 -b /data/limlab/Resource/Homer.preparse \
			-o {sampleDir}/{wildcards.sampleName}/Motif/Homer.all {input}
		"""


rule run_meme_motif_rand5k:
	input:
		sampleDir + "/{sampleName}/HomerPeak.factor/peak.exBL.1rpm.bed"
	output:
		sampleDir + "/{sampleName}/Motif/MEME.random5k/meme-chip.html"
	message:
		"Running MEME-ChIP motif search for random 5k TSS peaks [{wildcards.sampleName}]"
	shell:
		"""
		module purge
		module load MotifMEME/1.0

		n_loci=`cat {input} | wc -l`
		if [ $n_loci -eq 0 ];then
			echo -e "Warning: no peak found, creating empty file"
			touch {output}
			exit 0
		fi

		runMemeChipSingle.sh -g {genomeFa} -s 200 -p 4 -r 5000 -d {meme_db} \
			-o {sampleDir}/{wildcards.sampleName}/Motif/MEME.random5k {input}
		"""


rule draw_peak_heatmap_factor:
	input:
		bed = sampleDir + "/{sampleName}/HomerPeak.factor/peak.exBL.1rpm.bed",
		bw = sampleDir + "/{sampleName}/igv.bw"
	output:
		sampleDir + "/{sampleName}/HomerPeak.factor/heatmap.exBL.1rpm.png"
	message:
		"Drawing peak profile heatmap... [{wildcards.sampleName}]"
	shell:
		"""
		module purge
		module load ChIPseq/1.0

		n_loci=`cat {input.bed} | wc -l`
		if [ $n_loci -eq 0 ];then
			echo -e "Warning: no peak found, creating empty heatmap"
			touch {output}
			exit 0
		fi

		drawBigWigHeatmap.r -t {wildcards.sampleName} -m 0,0.5,2,0.5 -w 2000 -b 20 -s 3,6 \
			-o {sampleDir}/{wildcards.sampleName}/HomerPeak.factor/heatmap.exBL.1rpm \
			{input.bed} {input.bw}
		"""


rule draw_peak_heatmap_histone:
	input:
		bed = sampleDir + "/{sampleName}/HomerPeak.histone/peak.exBL.bed",
		bw = sampleDir + "/{sampleName}/igv.bw"
	output:
		sampleDir + "/{sampleName}/HomerPeak.histone/heatmap.exBL.png"
	message:
		"Drawing peak profile heatmap... [{wildcards.sampleName}]"
	shell:
		"""
		module purge
		module load ChIPseq/1.0

		n_loci=`cat {input.bed} | wc -l`
		if [ $n_loci -eq 0 ];then
			echo -e "Warning: no peak found, creating empty heatmap"
			touch {output}
			exit 0
		fi

		drawBigWigHeatmap.r -t {wildcards.sampleName} -m 0,0.5,2,0.5 -w 10000 -b 20 -c NFR,NUC -s 3,6 \
			-o {sampleDir}/{wildcards.sampleName}/HomerPeak.histone/heatmap.exBL \
			{input.bed} {input.bw}
		"""

'''
rule run_homermotif_no_ctrl:
	input:
		sampleDir + "/{sampleName}/HomerPeak.factor.noCtrl/peak.exBL.1rpm.bed"
	output:
		sampleDir + "/{sampleName}/HomerPeak.factor.noCtrl/peak.exBL.1rpm.bed.all.noBG/homerResults.html"
	message:
		"Running Homer motif search... [{wildcards.sampleName}]"
	shell:
		"""
		module load Motif/1.0
		runHomerMotif.sh -g {genome} -s 200 -p 4 -b /data/limlab/Resource/Homer.preparse -o {sampleDir}/{wildcards.sampleName}/HomerPeak.factor.noCtrl {input}
		"""
'''

## RPM-scaled bigWig
rule make_bigwig:
	input:
		sampleDir + "/{sampleName}/TSV"
	output:
		sampleDir + "/{sampleName}/igv.bw"
	message:
		"Making bigWig files... [{wildcards.sampleName}]"
	shell:
		"""
		module purge
		module load ChIPseq/1.0
		chip.tagDirToBigWig.sh -g {chrom_size} -o {output} {input}
		"""
#	params:
#		memory = "%dG" % (  cluster["make_bigwig"]["memory"]/1000 - 1 )

rule make_bigwig_ctr_rpm_subinput:
	input:
		chip = sampleDir + "/{sampleName}/igv.bw",
		ctrl = lambda wildcards: sampleDir + "/" + get_ctrl_name(wildcards.sampleName) + "/igv.bw"
	output:
		sampleDir + "/{sampleName}/igv.subInput.bw"
	message:
		"Making bigWig files, subInput ... [{wildcards.sampleName}]"
	shell:
		"""
		module purge
		module load ChIPseq/1.0
		bigWigSubtract.sh -g {chrom_size} -m 5G -t -1000 {output} {input.chip} {input.ctrl}
		"""

##### Average bigWig files
def get_bigwig_rep(groupName, srcDir):
	repL = samples.Name[samples.Group == groupName].tolist()
	return map(lambda x: srcDir + "/" + x + "/igv.bw", repL)

rule make_bigwig_avg:
	input:
		lambda wildcards: get_bigwig_rep(wildcards.groupName, sampleDir)
	output:
		bigWigDir_avg + "/{groupName}.avg.bw"
	message:
		"Making average bigWig files... [{wildcards.groupName}]"
	params:
		memory = "9G"
	shell:
		"""
		module purge
		module load ChIPseq/1.0
		N=`ls {input} | wc -l`
		if [ $N -gt 1 ];then
			makeBigWigAverage.sh -g {chrom_size} -m {params.memory} -o {output} {input}
		else
			cp -v {input} {output}
		fi
		"""

def get_input_group(groupName):
	sampleName = samples.Name[samples.Group == groupName].tolist()
	assert( len(sampleName) >= 1 )
	sampleName = sampleName[0]

	ctrlName = samples.Ctrl[samples.Name == sampleName].tolist()
	assert( len(ctrlName) >= 1 )
	ctrlName = ctrlName[0]

	ctrlGroup = samples.Group[samples.Name == ctrlName].tolist()
	assert( len(ctrlGroup) == 1 )
	ctrlGroup = ctrlGroup[0]
	return ctrlGroup

rule make_bigwig_avg_subinput:
	input:
		chip = bigWigDir_avg + "/{groupName}.avg.bw",
		ctrl = lambda wildcards: bigWigDir_avg + "/" + get_input_group(wildcards.groupName) + ".avg.bw",
	output:
		bigWigDir_avg + "/{groupName}.avg.subInput.bw"
	message:
		"Making input-subtracted average bigWig files... [{wildcards.groupName}]"
	params:
		memory = "9G"
	#	memory = "%dG" % (  cluster["make_bigwig_subtract"]["memory"]/1000 - 1 )
	shell:
		"""
		module purge
		module load ChIPseq/1.0
		bigWigSubtract.sh -g {chrom_size} -m {params.memory} -t -1000 {output} {input.chip} {input.ctrl}
		"""
