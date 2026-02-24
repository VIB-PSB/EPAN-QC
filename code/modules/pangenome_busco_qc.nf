/*
 * Pangenome BUSCO QC workflow: run BUSCO on a set of genomes from a pangenome.
 * 
 * For each genome in the pangenome list, run BUSCO using the provided protein file.
 * Every entry in the pangenome list REQUIRES a protein file: the calling workflow (epan_qc.nf) should have asserted this.
 * 
 * The output of this workflow consists of the BUSCO output per genome entry, as well as a list of proteins that were identified to be BUSCO hits.
 */
workflow pangenome_busco_qc {
	take:
		species_info				// Object containing information about the species/genus that constitutes the pangenome
		genomes						// List of genome entries that consistute the pangenome, each with their own information (name, protein file location, etc.)
		busco_settings				// Settings for the BUSCO analysis (lineage database, etc.)
		persistant_datadir			// Location where the BUSCO reference data will be stored
	main:
		//1) Download the busco lineage database file
		download_busco_database(busco_settings.database,persistant_datadir)
		//2) Run busco on each genome from the pangenome dataset
		run_busco(genomes,busco_settings.database,download_busco_database.out)
		//3) Generate overview based on the BUSCO results for all pan-genomes
		generate_overview(species_info,run_busco.out[0].collect(flat:false))
		//4.1) Merge the proteins that were selected as BUSCO genes into a single FASTA file per genome entry
		//4.2) Generate a file listing the locations of the BUSCO hits FASTA files
		//merge_busco_hits(genomes,run_busco.out[1])
		//busco_hits_overview_file(species_info,merge_busco_hits.out.collect(flat:false))
	emit:
		generate_overview.out
}


// Generate general table overview of all the processed genome entries for this pangenome
// The output consists of this table overview written to a file. 
// This will make comparison to other QC metrics significantly easier
process generate_overview {
	input:
	val species_info
	val busco_outputs

	output:
	path output_file_name
	
	script:
	output_file_name	= "busco.overview.${species_info.name_ns}.txt"
	output_file_path	= "${workDir}/${output_file_name}"	//simply writing to a file like this in nextflow, puts the file in the execution location!
	//Create the overview file by iterating over all busco files and then concatening results
	output_file 		= file("${output_file_path}")
	output_file.text 	= "#QCTYPE=BUSCO\n#GenomeName\tTotal\tComplete\tMissing\n"
	for (data_entry in busco_outputs){	//data-entry is tuple containing genome-entry and path with output from omark
		genome_name		= data_entry[0].name;
		json_path		= data_entry[1].toString()
		if((new File(json_path)).exists()){
			json			= new groovy.json.JsonSlurper().parse(new File(json_path))
			num_complete	= json.results["Complete BUSCOs"]				//Key changed from ['Complete'] to ['Complete BUSCOs'] between 5.4 and 5.8
			num_fragmented	= json.results["Fragmented BUSCOs"]				//Key changed from ['Fragmented'] to ['Fragmented BUSCOs'] between 5.4 and 5.8
			num_missing		= json.results["Missing BUSCOs"]				//Key changed from ['Missing'] to ['Missing BUSCOs'] between 5.4 and 5.8
			num_total		= num_complete + num_fragmented + num_missing
			output_file.append(genome_name+"\t"+num_total+"\t"+num_complete+"\t"+num_missing+"\n")
		}
	}
	"""
	mv ${output_file_path} . 
	"""
}

// Merge all the genes that were seen as BUSCO hits into a single FASTA file (per genome entry)
// This file can subsequently be exported, to be used for other purposes.
process merge_busco_hits { 
	input:
	val genome_entry
	val busco_hits_directory

	output:
	tuple val(genome_entry.name), path(merged_busco_hits)

	script:
	merged_busco_hits	= "${genome_entry.name_ns}.busco_hits.fasta"
	"""
	cat ${busco_hits_directory}/*.faa > ${merged_busco_hits}
	"""	
}

// Create a simple tab-delimited file containing the genome-entries, and the location of the associated BUSCO hit files.
process busco_hits_overview_file {
	input:
	val species_info
	val entries_files_list

	output:
	path busco_hits_name

	script:
	busco_hits_name		= "busco_hits_${species_info.name_ns}.txt"
	busco_hits_path		= "${workDir}/${busco_hits_name}"
	busco_hits_file		= file(busco_hits_path)
	for(data_entry in entries_files_list){
		genome_entry_name	= data_entry[0]
		protein_file_path	= data_entry[1]
		busco_hits_file.append(genome_entry_name+"\t"+protein_file_path+"\n")
	}
	"""
	mv ${busco_hits_file} . 
	"""
}


// Run BUSCO on a single genome from the pangenome data list.
// Output consists of the BUSCO JSON result file, and the directory where all the single BUSCO hits are stored
process run_busco {
	label 'busco'

	input:
	val genome_entry
	val busco_db_lineage_name
	val busco_db_lineage_path

	output:
	tuple val(genome_entry), path(json_result_file)
	path busco_sequences_dir

	script:
	fasta_file_path		= genome_entry.proteins
	storage_name		= "busco-${genome_entry.name_ns}"
	json_result_file	= "${storage_name}/short_summary.specific.${busco_db_lineage_name}.${storage_name}.json"
	busco_sequences_dir	= "${storage_name}/run_${busco_db_lineage_name}/busco_sequences/single_copy_busco_sequences/"

	"""
	busco --cpu 1 --in ${fasta_file_path} --out ${storage_name} --mode proteins --lineage_dataset ${busco_db_lineage_path} --offline
	"""
}


// BUSCO uses lineage data files.
// In order to prevent the file being downloaded multiple times while running/debugging the workflow,
// we download the file once, and then provide it explicitely to all subsequent BUSCO analyses.
// We store this file in a data directory outside of the workflow, so it can be re-used for the analysis of multiple pangenomes.
process download_busco_database {
	label 'busco'

	storeDir "${persistant_datadir}"

	input:
	val db_lineage_name
	val persistant_datadir

	output: 
	path "busco_downloads/lineages/${db_lineage_name}"

	script:
	"""
	busco --download ${db_lineage_name}
	"""
}

