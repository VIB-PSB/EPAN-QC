/*
 * Liftoff QC workflow: 
 * 
 * For each genome in the pangenome list, run Liftoff QC using the provided protein file.
 * The return value consists of the generated output files.
 * 
 */
workflow pangenome_liftoff_qc {
	take:
		species_info
		genomes
		liftoff_settings
		persistent_datadir
	main:
		//1) Preliminary setup to run Liftoff : create the distance metric between different genomes
		all_genomes	= genomes.collect()
		mash_settings(liftoff_settings)
		generate_mash_sketches(species_info,genomes,mash_settings.out)
		merge_mash_sketches(species_info,generate_mash_sketches.out.collect(),mash_settings.out)
		generate_mash_distance(species_info,merge_mash_sketches.out,genomes,mash_settings.out)
		generate_distance_matrix(species_info,all_genomes,generate_mash_distance.out.collect(),mash_settings.out)	//out[0]: matrix, out[1]: path to phylip file
		order_genomes(generate_distance_matrix.out[0],all_genomes)	//From avg LARGEST distance to avg LOWEST distance	--> The first genomes are the most dissimilar
		//2) Use the sorted list of genomes to run Liftoff
		determine_reference_genomes(order_genomes.out,liftoff_settings)		//The liftoff settings determine number of required reference genomes
		genome_combinations	= (all_genomes.map{ge->ge.name}).flatten().combine(determine_reference_genomes.out.flatten())	//Generate combinations of reference genomes with other genomes
		genome_combinations	= genome_combinations.filter{ge -> ge[0]!=ge[1]}	//Remove those combinations where the reference genome is the same as the target genome
		run_liftoff(genome_combinations,all_genomes)	//output consists of the species-combination used, as well as the newly generated GFF file for the target genome
		/*
		sort_liftoff(run_liftoff.out)
		*/
		
	//emit:
	//	generate_overview.out
}




// Sort the liftoff generated GFF file
process sort_liftoff {
	input:
	val liftoff_result

	output:
	stdout

	script:

	println(liftoff_result)

	"""
	"""
}


// Run Liftoff between the reference genome and the target genome
process run_liftoff {
	input:
	val genome_combination
	val genomes

	output:
	tuple val(target_name), val(reference_name), path(target_local_gff)

	script:
	genomes_mapping		= genomes.collectEntries{ge->[(ge.name):ge]}
	//create utility variables
	target_name		= genome_combination[0]
	reference_name	= genome_combination[1]
	target			= genomes_mapping[genome_combination[0]]	//0: name of target genome
	reference		= genomes_mapping[genome_combination[1]]	//1: name of reference genome
	//Define 'local' names of the data, which we copy in order to prevent new data files being put in the original data paths
	//E.g. liftoff produced .fai files for the genome FASTA files, and places them in the same directory as those FASTA files
	//This is undesired behaviour!
	reference_local_gff		= "${reference.name_ns}.gff"
	reference_local_genome	= "${reference.name_ns}.fasta"
	target_local_gff		= "${target.name_ns}.liftoff.gff"
	target_local_genome		= "${target.name_ns}.fasta"
	//1) copy the used GFF/FASTA files (in order to prevent index files being made in the original data repos)
	//2) Perform liftoff
	//3) remove copied files to clean up disk space
	
	"""
	cp ${reference.gff} ${reference_local_gff}
	cp ${reference.genome} ${reference_local_genome}
	cp ${target.genome} ${target_local_genome}
	liftoff -g ${reference_local_gff} -o ${target_local_gff} ${target_local_genome} ${reference_local_genome}
	rm ${reference_local_gff}
	rm ${reference_local_genome}
	rm ${target_local_genome}
	"""
}


// Determine the reference genomes, based on liftoff settings and ordered list of genomes (based on avg max)
process determine_reference_genomes {
	input:
	val sorted_genomes_list
	val liftoff_settings

	output:
	val reference_genomes

	exec:
	reference_genomes	= []
	max_ref_genomes		= liftoff_settings.liftoff.num_reference_genomes?liftoff_settings.liftoff.num_reference_genomes:1;
	if(max_ref_genomes > sorted_genomes_list.size()){max_ref_genomes = sorted_genomes_list.size()}
	for(i=0;i<max_ref_genomes;i++){
		reference_genomes.add(sorted_genomes_list.get(i))
	}
}


//Sort the genomes from the pangenome, using the average distance between genomes to correctly sort the genomes
// --> From average LARGEST distance to average SMALLEST distance
// --> We use the genome(s) with the average LARGEST distance as reference for Liftoff
process order_genomes {
	input:
	val distance_matrix
	val genomes

	output:
	val(ordered_distances)

	exec:
	avg_distances	= [:]
	for(genome_entry1 in genomes){
		if(!distance_matrix[genome_entry1.name]){exit 1, "Failed to generate distance matrix entry for genome entry ${genome_entry1.name}"}
		avg_distance	= 0.0
		for(genome_entry2 in genomes){
			if(!distance_matrix[genome_entry1.name][genome_entry2.name]){exit 1, "Failed to generate distance between ${genome_entry1.name} and ${genome_entry2.name}"}
			avg_distance+=Double.parseDouble(distance_matrix[genome_entry1.name][genome_entry2.name])
		}
		avg_distances[genome_entry1.name]	= avg_distance
	}
	ordered_distances	= avg_distances.keySet().sort{-avg_distances[it]}
}



//Based on the Mash distances files, generate a distance matrix between the genomes of the pangenome
//We need to use a script with generated output file in order to ensure that process-result is cached (otherwise subsequent processes are not cached as well)
process generate_distance_matrix{
	input:
	val species_info
	val genomes
	val mash_distance_files
	val mash_settings

	output:
	val distance_matrix
	path dm_file_name

	script:
	//1) Create reverse mapping of the used fasta files to the genome entry names (because Mash uses the Fasta file paths as identifiers)
	fasta_name_mapping	= [:]
	for(genome_entry in genomes){
		fasta_file	= genome_entry[mash_settings.data_type]	//Should always work. Incorrect settings should have crashed/exited before
		genome_name	= genome_entry.name
		fasta_name_mapping[fasta_file]	= genome_name
	}
	//2) Read the distance files, and map the distances between the fasta files to distances between genome entries
	distance_matrix	= [:]
	for(mash_distance_file_path in mash_distance_files){
		mash_distance_file	= file(mash_distance_file_path)
		mash_distance_data	= (mash_distance_file.text).split("\n")
		for(mash_distance_entry in mash_distance_data){
			mash_distance_entry_data	= mash_distance_entry.split("\t")
			if(mash_distance_entry_data.length >= 5){
				fasta_reference		= mash_distance_entry_data[0]
				fasta_query			= mash_distance_entry_data[1]
				mash_distance		= mash_distance_entry_data[2]
				//lookup genome entry names
				if(fasta_name_mapping[fasta_reference] && fasta_name_mapping[fasta_query]){
					name_reference	= fasta_name_mapping[fasta_reference]
					name_query		= fasta_name_mapping[fasta_query]
					if(!distance_matrix[name_reference]){distance_matrix[name_reference] = [:]}
					distance_matrix[name_reference][name_query]	= mash_distance
				}
			}
		}
	}
	//3) Write the distance matrix to file
	dm_file_name	= "distance_matrix.${species_info.name_ns}.${mash_settings.file_suffix}.phylip"
	dm_file_path	= "${workDir}/${dm_file_name}"
	dm_file			= file(dm_file_path)
	dm_file.text	= distance_matrix.size()+"\n"
	for(entry1 in distance_matrix){
		entry_name1	= entry1.key
		line	= "${entry_name1}"
		for(entry2 in distance_matrix){
			entry_name2	= entry2.key
			dist_raw	= distance_matrix[entry_name1][entry_name2]
			dist_dbl	= (dist_raw instanceof Double)?dist_raw:Double.parseDouble(dist_raw)
			line	= line+" "+dist_dbl
		}
		dm_file.append(line+"\n")
	}
	"""
	mv ${dm_file_path} .
	"""
}


//Generate distance metric betwen the genomes of the pangenome
//This is an all-vs-all 
process generate_mash_distance {
	input:
	val species_info
	val mash_sketch_file
	val genome_entry
	val mash_settings

	output:
	path(mash_dist_file)

	script:
	//Define the output file name for the distance results for the entry 
	mash_dist_file	= "mash_dist.${species_info.name_ns}.${genome_entry.name_ns}.${mash_settings.file_suffix}.txt"
	fasta_file		= genome_entry[mash_settings.data_type]

	"""
	mash dist -p 1 $mash_sketch_file ${fasta_file} > $mash_dist_file
	"""
}


//Merge all the generate mash sketches into a single sketch
process merge_mash_sketches {
	input:
	val species_info
	val mash_sketches
	val mash_settings

	output:
	path merged_mash_sketch

	script:
	merged_mash_sketch	= "mash_sketch.${species_info.name_ns}.${mash_settings.file_suffix}.msh"
	mash_sketch_list	= []
	for(mash_sketch in mash_sketches){mash_sketch_list.add(mash_sketch.toString())}
	mash_sketch			= String.join(" ",mash_sketch_list)

	"""
	mash paste ${merged_mash_sketch} ${mash_sketch}
	"""
}


//Run the mash sketch program for a single genome entry, with the goal to combine them later on.
//This can be done on genome/cds/proteins
process generate_mash_sketches {
	input:
	val species_info
	val genome_entry
	val mash_settings

	output:
	path mash_sketch_name

	script:
	if(!(genome_entry[mash_settings.data_type])){exit 1, "ERROR: Missing FASTA file ${mash_settings.data_type} for genome entry ${genome_entry.name} for Liftoff QC / MASH. Data type ${mash_settings.data_type} is defined in mash-settings of qc.json"}
	fasta_file			= genome_entry[mash_settings.data_type]
	mash_sketch_name	= "mash_sketch.${species_info.name_ns}.${genome_entry.name_ns}.${mash_settings.file_suffix}.msh"

	"""
	mash sketch -p 1 -o ${mash_sketch_name} -s ${mash_settings.sketch_size} ${mash_settings.sketch_options} ${fasta_file}
	"""
}

//Create consistent overview of Mash settings with default values, unless overwritten by the QC configuration file
process mash_settings {
	input:
	val liftoff_settings

	output:
	val mash_settings

	exec:
	mash_settings					= (liftoff_settings.mash)?liftoff_settings.mash:[:]
	mash_settings.data_type			= (mash_settings.data_type)?mash_settings.data_type:"proteins"
	mash_settings.sketch_size		= (mash_settings.sketch_size)?mash_settings.sketch_size:10000
	mash_settings.sketch_options	= (mash_settings.data_type == "proteins")?"-a":"-k 21"	//use fixed k-mer (auto 9 for prot) in order to be able to combine sketches
	mash_settings.file_suffix		= "${mash_settings.data_type}.${mash_settings.sketch_size}"
}