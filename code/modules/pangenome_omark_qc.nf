/*
 * OMArk QC workflow: run OMARK on a set of genomes from a pangenome.
 * 
 * For each genome in the pangenome list, run OMArk QC using the provided protein file.
 * Every entry in the pangenome list REQUIRES a protein file: the calling workflow (epan_qc.nf) should have ascertained this.
 *
 * The output of this workflow consists of 
 * 1) a file containing the OMARK scores per genome entry
 * 2) a file containing the OMARK hits per genome entry
 */
workflow pangenome_omark_qc {
	take:
		species_info			// Object containing information about the species/genus that constitutes the pangenome
		genomes					// List of genome entries that consistute the pangenome, each with their own information (name, protein file location, etc.)
		omark_settings			// Settings for the OMARK analysis (reference DB, taxonomy DB, etc.)
		persistent_datadir		// Location where the OMARK reference data will be stored
	main:
		//1) Setup OMArk : download the database file to be used for the analysis
		download_omark_database(omark_settings.url,omark_settings.database,persistent_datadir)
		//2) Setup taxonomy SQLite database : download the tax.sqlite database (preprocessed version available from PSB server)
		download_tax_database(persistent_datadir,omark_settings)
		//3) Run omamer on the protein FASTA file for each entry of the pangenome dataset
		run_omamer(genomes,download_omark_database.out)
		//4) Run omark on the output of omamer + database file 
		run_omark(species_info.tax_id,run_omamer.out,download_omark_database.out,download_tax_database.out)
		//5) Generate overview based on the provided data file
		generate_overview(species_info,run_omark.out[0].collect(flat:false))
		//6) Generate overview file of the OMARK hits per genome entry
		//omark_hits_overview_file(species_info,run_omark.out[1].collect(flat:false))
	emit:
		//[qc_type:"OMARK",overview:generate_overview.out]
		generate_overview.out
		//result	= [qc_type:"OMARK",overview:generate_overview.out]
		//generate_overview.out		// Tab delimited file containing the OMARK results per genome entry
		//omark_hits_overview_file.out
		//omark_hits_overview_file.out.map{file->tuple(file,file.toRealPath().toString())}// Tab delimited file containing the OMARK hit file per genome entry
}

// Create tab-delimited file containing the OMArk results per genome entry.
process generate_overview{
	input:
	val species_info
	val omark_outputs

	output:
	path "${output_file_name}"

	script:
	output_file_name	= "omark.overview.${species_info.name_ns}.txt"
	output_file_path	= "${workDir}/${output_file_name}"
	//create the overview file by iterating over all the result files, and merging the results
	output_file			= file("${output_file_path}")
	output_file.text	= "#QCTYPE=OMARK\n#GenomeName\tTotal\tComplete\tMissing\n"
	for (omark_result_entry in omark_outputs){
		genome_name	= omark_result_entry[0].name
		omark_path	= omark_result_entry[1].toString()
		if((new File(omark_path)).exists()){
			omark_results	= file(omark_path).text.split("\n")	//[0:complete,1:duplicate,2:missing]
			num_complete	= Integer.parseInt(omark_results[0].trim())
			num_missing		= Integer.parseInt(omark_results[2].trim())
			num_total		= num_complete + num_missing
			//Create percentages, so the data is comparable to that of other methods
			perc_complete	= 100.0 * num_complete / num_total
			perc_missing	= 100.0 * num_missing / num_total
			//output_file.append(genome_name+"\t"+num_total+"\t"+num_complete+"\t"+num_missing+"\n")
			output_file.append(genome_name+"\t"+100.0+"\t"+perc_complete+"\t"+perc_missing+"\n")
		}
	}
	"""
	mv ${output_file_path} . 
	"""
}


// Generate a simple tab-delimited file, mapping the genome entries to the FASTA files with OMArk hits
process omark_hits_overview_file {
	input:
	val species_info
	val entries_file_list

	output:
	path("${omark_hits_name}")

	script:
	omark_hits_name	= "omark_hits_${species_info.name_ns}.txt"
	omark_hits_path	= "${workDir}/${omark_hits_name}"		//workaround issue with workDir instantiation
	omark_hits_file	= file(omark_hits_path)		//simply writing to a file like this in nextflow, puts the file in the execution location!
	for(data_entry in entries_file_list){
		genome_entry_name	= data_entry[0].name
		protein_file_path	= data_entry[1]
		omark_hits_file.append(genome_entry_name+"\t"+protein_file_path+"\n")
	}
	//Move from global work dir to task dir
	"""
	mv ${omark_hits_path} . 
	"""
}



// Run OMArk, using OMAmer results.
// After running OMArk, we simply extract the results and generated a simple file.
process run_omark {
	label 'omark'

	input: 
	val tax_id
	tuple val(genome_entry), val(omamer_output), val(fasta_file_path)
	val omark_database_path
	val tax_database_path

	output:
	tuple val(genome_entry), path(result_path)
	tuple val(genome_entry), path(mapped_fasta)

	script:
	storage_name	= "omark-${genome_entry.name_ns}"
	base_name		= (new File(omamer_output.toString())).getName()
	base_name		= base_name.substring(0,base_name.indexOf(".omamer"))
	summary_path	= "${storage_name}/${base_name}_detailed_summary.txt"
	result_path		= "omark.result.${genome_entry.name_ns}.txt"
	mapped_fasta	= "${storage_name}/${base_name}_mapped.fasta"

	"""
	omark -d ${omark_database_path} -f ${omamer_output} -of ${fasta_file_path} -o ${storage_name} -t ${tax_id} -e ${tax_database_path}
	cat ${summary_path} | grep 'Single:' | cut -d ':' -f 2 | sed 's/(.*//g' | sed 's/^[ ]*//g' > ${result_path}
	cat ${summary_path} | grep 'Duplicated:' | cut -d ':' -f 2 | sed 's/(.*//g' | sed 's/^[ ]*//g' >> ${result_path}
	cat ${summary_path} | grep 'Missing:' | cut -d ':' -f 2 | sed 's/(.*//g' | sed 's/^[ ]*//g' >> ${result_path}
	"""
}


// Run OMAmer, which generates BLAST-like results to be used as input for OMArk
// This is done per genome-entry. 
process run_omamer {
	label 'omark'

	input:
	val genome_entry
	val omark_database_path

	output:
	tuple val(genome_entry), path("*.omamer"), val(fasta_file_path)

	script:
	fasta_file_path	= genome_entry.proteins
	storage_name	= "omamer-${genome_entry.name_ns}"

	"""
	omamer search --db ${omark_database_path} --query ${fasta_file_path} --out ${storage_name}.omamer
	"""
}


// Download the ETE3 database from a PSB webserver in order to re-use this,
// rather than rebuild it from scratch (and store it in users home folder)
//
// The ETE3 database is a taxonomy SQLite database, making it possible to simply copy the file containing the database.
process download_tax_database {
	storeDir "${persistant_datadir}"
	
	input:
	val persistant_datadir
	val omark_settings

	output:
	path "${eta3_unzipped}"

	script:
	// The preprocessed ETE3 databases are available are a remote URL
	if(omark_settings.ete3_base && omark_settings.ete3_traverse){
		ete3_db_url			= omark_settings.ete3_base
		ete3_db_trav_url	= omark_settings.ete3_traverse

		ete3_db_base	= ete3_db_url.tokenize('/')[-1]
		ete3_trav_base	= ete3_db_trav_url.tokenize('/')[-1]
		eta3_unzipped	= ete3_db_base.replaceFirst(/\.[^.]+$/,'')

		"""
		wget ${ete3_db_url}  && gunzip ${ete3_db_base}
		wget ${ete3_db_trav_url} && gunzip ${ete3_trav_base}
		"""
	}
	// The preprocssed ETE3 databases are NOT available at a remote URL. 
	// We need to use the OMARK pipeline to force download the
	else{
		exit 1, "Configuration file issue : ETE3 URLs not defined"
	}
}


// Download the OMArk database to be used and shared between multiple concurrent running analyses.
// The data is stored in a persistent data directory outside of the workflow, so it can easily be re-used between multiple OMARK QC runs.
process download_omark_database {
	storeDir "${persistant_datadir}"

	input:
	val base_url
	val database_name
	val persistant_datadir

	output: 
	path "${database_name}.h5"

	script:
	db_url	= base_url+database_name+".h5"
	"""
	wget ${db_url}
	"""
}
