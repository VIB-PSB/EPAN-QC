/*
 * Generate a phylogenetic tree of all the genomes present in the pangenome
 */
workflow pangenome_species_tree {
	take:
		species_info
		genomes
		phylogeny_settings
	main:
		//Prepare data for OrthoFinder : renaming of names (e.g. COL0->0, AN1->1, etc.) and renaming of gene-ids. 
		prepare_orthofinder_data(genomes,genomes.collect())
		fasta_db_combinations	= prepare_orthofinder_data.out.combine(prepare_orthofinder_data.out)
		//Merge the SequenceIds.txt and SpeciesIds.txt files together for the genome entries
		merge_id_mapping_files(prepare_orthofinder_data.out.collect(flat:false))
		//Run DIAMOND on all combinations
		run_diamond(fasta_db_combinations,phylogeny_settings)
		//Run OrthoFinder (force Nextflow to stage all files within the same folder)
		//run_orthofinder()

		//1st part: run diamond
		//create_proteome_file(species_info,genomes.collect())
		//create_diamond_db(species_info,create_proteome_file.out)
		//run_diamond(species_info,genomes,create_diamond_db.out)
		//2nd part: prepare orthofinder data
		//prepare_orthofinder_data


		//2nd part: run orthofinder using the pregenerated DIAMOND output


	//
	//create_species_tree(all_genomes)
		
	//emit:
}

// Merge the SequenceIds and SpeciesIds.txt files together
process merge_id_mapping_files {
	input:
	val orthofinder_input_entries

	output:
	tuple path(merged_species_id_mapping), path(merged_sequence_id_mapping)

	script:
	merged_species_id_mapping	= "SpeciesIDs.txt"
	merged_sequence_id_mapping	= "SequenceIDs.txt"
	
	species_id_files	= []
	sequence_id_files	= []
	for(entry in orthofinder_input_entries){
		species_id_files[entry[0]]	= entry[1].toString()
		sequence_id_files[entry[0]]	= entry[2].toString()
	}
	species_list_string		= String.join(" ",species_id_files)
	sequence_list_string	= String.join(" ",sequence_id_files)

	"""
	cat ${species_list_string} > ${merged_species_id_mapping}
	cat ${sequence_list_string} > ${merged_sequence_id_mapping}
	"""
}


// Prepare the orthofinder data
// 1) Rename species to numeric versions
// 2) Create per-species DIAMOND DB
process prepare_orthofinder_data {
	input:
	val genome_entry
	val genomes			//necessary to get the correct index

	output:
	tuple val(num_id), path(species_mapping_file_path), path(gene_id_mapping_file_path), path(new_fasta_file_path), path(diamond_db_path)

	script:

	//Step 1: get correct numeric ID for the genome entry
	num_id	= -1
	for(i=0;i<genomes.size();i++){if(genomes.get(i).name == genome_entry.name){num_id = i}}
	if(num_id == -1){exit 1,"Could not match for genome ${genome_entry.name} for orthofinder prep"}
	new_genome_name	= "Species${num_id}"
	//Step 2: Define the different output files to be generated
	species_mapping_file_path	= "SpeciesIDs${num_id}.txt"
	gene_id_mapping_file_path	= "SequenceIDs${num_id}.txt"
	new_fasta_file_path			= "${new_genome_name}.fa"
	diamond_db_path				= "diamondDB${new_genome_name}.dmnd"

	"""
	echo "${num_id}: ${genome_entry.name}" > ${species_mapping_file_path}
	
	awk '/^>/ { 
		new_id = "${num_id}_" i++
		print ">" new_id > "${new_fasta_file_path}"
		sub(/^>/,"")
		print new_id ": " \$0 > "${gene_id_mapping_file_path}"
		next
	}
	{print > "${new_fasta_file_path}"}
	' ${genome_entry.proteins_tree}

	diamond makedb --threads 1 --in ${new_fasta_file_path} --db ${diamond_db_path}
	"""
}


// Run DIAMOND search for a combination of genome-entries. 
process run_diamond {
	input:
	val genome_combination
	val phylogeny_settings

	output:
	stdout
	//path diamond_output_file

	script:
	//Determine the correct data entries from the genome-entry combination
	genome_id_ref	= genome_combination[0]
	diamond_db_ref	= genome_combination[4]
	genome_id_query	= genome_combination[5]
	fasta_query		= genome_combination[8]
	//The output file is dependent on the correct numeric genome identifiers
	diamond_output_file	= "Blast${genome_id_ref}_${genome_id_query}.txt"
	optional_settings	= (phylogeny_settings.diamond)?phylogeny_settings.diamond:""

	"""
	diamond blastp --threads 1 --db ${diamond_db_ref} --query ${fasta_query} --out ${diamond_output_file} ${optional_settings} --compress 1
	"""
	
}