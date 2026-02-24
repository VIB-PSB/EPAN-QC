#!/usr/bin/env nextflow

import groovy.json.JsonOutput

/**
 * Quality Control (QC) for pangenomes.
 * Developed within the context of ELIXIR BFSP, E-PAN project.
 * 
 * Software released under the MIT license.
 * See LICENSE.txt for more information.
 */

/**
 * Short description (see README for more information)
 * ------------------------------------------------------
 * This is a nextflow pipeline designed to perform quality control (QC) on pangenomes.
 * Each pangenome consists of a set of genome sequences, together with the associated gene annotations.
 * 
 * The QC pipeline attempts two major things:
 * 1) Check whether the annotation of each of the genomes is sufficient.
 *    This is done by using the OMARK and BUSCO programs.
 *    This thus outputs a set of scores per genome, allowing comparison between them.
 * 2) Attempt to improve the annotation using Liftoff
 *
 * 
 * Usage:
 * -------
 * 1) Create JSON file containing content of the pangenome (default example included)
 * 2) Create JSON file containing settings for the QC (default example included)
 * 2) Run the nextflow pipeline, providing the JSON file as parameter
 * 3) Output files will be generated in the provided output directory
 */

//enable modules
nextflow.enable.dsl=2
//Define usage function
def helpMessage(){
	log.info"""
	Usage:
	The typical command for running the pipeline is as follows:
	nextflow run epan_qc.nf --pan <PANGENOME-CONFIG-FILE> --qc <QC-CONFIG-FILE> --outdir <OUTPUT-DIRECTORY> [--tmp <TMP-DIRECTORY>]
	""".stripIndent()
}

//Import modules
include {pangenome_busco_qc} from "${baseDir}/modules/pangenome_busco_qc"
include {pangenome_omark_qc} from "${baseDir}/modules/pangenome_omark_qc"
include {pangenome_liftoff_qc} from "${baseDir}/modules/pangenome_liftoff_qc"
include {pangenome_species_tree} from "${baseDir}/modules/pangenome_species_tree"
include {pangenome_overview_qc} from "${baseDir}/modules/pangenome_overview_qc"

//Input parameters
params.help	= false	//prevent a warning of undefined parameter
if(params.help){helpMessage() ; exit 0}
if(!params.pan){helpMessage() ; exit 1}
if(!params.qc){helpMessage() ; exit 1}
if(!params.outdir){helpMessage() ; exit 1}

//Parse the JSON file data / qc configuration files
if(!(new File(params.pan)).exists()){exit 1, "Pangenome data file does not exist at location "+params.pan}
if(!(new File(params.qc)).exists()){exit 1, "QC config file does not exist at location "+params.qc}
def pangenome_data	= new groovy.json.JsonSlurper().parse(new File(params.pan))
def qc_config		= new groovy.json.JsonSlurper().parse(new File(params.qc))

//Check required fields:
//1) pangenome should have a storage location (storage.path),
//2) pangenome should have a species (species.name, species.tax_id)
//3) pangenome should consist of at least one genome, represented by an entry in de genomes-list.
if(!pangenome_data.pangenome.species || !pangenome_data.pangenome.species.name || !pangenome_data.pangenome.species.tax_id){exit 1, "ERROR: configuration issue in pangenome JSON file ${params.pan}, missing entry pangenome.species.name or pangenome.species.tax_id"}
if(!pangenome_data.pangenome || !pangenome_data.pangenome.genomes){exit 1, "ERROR: configuration issue in pangenome JSON file ${params.pan}, missing entry pangenome.genomes"}
if(!pangenome_data.storage || !pangenome_data.storage.path){exit 1, "ERROR: configuration in in pangenome JSON file ${params.pan}, missing entry storage.path"}

//Ensure the output directory exists
if(!(new File(params.outdir)).exists()){(new File(params.outdir)).mkdirs()}

//Define the persistent tmp directory. In this directory persistent data for OMARK/BUSCO/etc. will be stored and re-used between runs
//This is mostly applicable for the reference databases.
def tmp_dir_path	= (params.tmp)?"${params.tmp}":"${params.outdir}/tmp/";
if(!(new File(tmp_dir_path)).exists()){(new File(tmp_dir_path)).mkdirs()}

//Check if paths where shared and persistant data (e.g. reference database) exist.
//These are the subdirectories where files will be downloaded into.
def persistant_datadirs	= [
	busco:"${tmp_dir_path}/busco_data/",
	omark:"${tmp_dir_path}/omark_data/",
	liftoff:"${tmp_dir_path}/liftoff_data"
]
persistant_datadirs.each{qc_type,persistant_datadir->if(!(new File(persistant_datadir)).exists()){(new File(persistant_datadir)).mkdirs()}}

//Execute the different workflows, depending on the QC configuration settings
workflow {
	//Define which QC tools are run, based on settings in the QC config file
	run_busco	= qc_config.qc && qc_config.qc.busco && qc_config.qc.busco.enabled
	run_omark	= qc_config.qc && qc_config.qc.omark && qc_config.qc.omark.enabled
	run_liftoff	= qc_config.qc && qc_config.qc.liftoff && qc_config.qc.liftoff.enabled
	create_tree	= qc_config.phylogeny && qc_config.phylogeny.enabled

	log.info"""
	Running pangenome QC pipeline for species ${pangenome_data.pangenome.species.name} with ${pangenome_data.pangenome.genomes.size()} genomes
	  1) BUSCO : ${run_busco}
	  2) OMARK : ${run_omark}
	  3) LIFTOFF : ${run_liftoff}
	  4) Create Tree : ${create_tree}
	""".stripIndent()

	//Always run this check first, as it can generated missing proteins files if the CDS file is defined.
	validate_genome_entries(pangenome_data.storage.path,Channel.fromList(pangenome_data.pangenome.genomes))
	normalize_genome_entries(validate_genome_entries.out)
	normalize_species(pangenome_data.pangenome.species)

	//Run the different QC methodologies, as selected for in the QC configuration file
	//All these can be run in parallell independently from one another
	busco_ch	= run_busco?pangenome_busco_qc(normalize_species.out,normalize_genome_entries.out,qc_config.qc.busco.settings,persistant_datadirs.busco):Channel.empty()
	omark_ch	= run_omark?pangenome_omark_qc(normalize_species.out,normalize_genome_entries.out,qc_config.qc.omark.settings,persistant_datadirs.omark):Channel.empty()
	liftoff_ch	= run_liftoff?pangenome_liftoff_qc(normalize_species.out,normalize_genome_entries.out,qc_config.qc.liftoff.settings,persistant_datadirs.liftoff):Channel.empty()
	//Create a merged channel, which allows us to 'wait' for the results of all channels
	merged_ch	= busco_ch.mix(omark_ch,liftoff_ch)

	//Generate the final output content
	params.outdir_abs = file(params.outdir).toAbsolutePath()
	pangenome_overview_qc(normalize_species.out,merged_ch.collect(),params.outdir_abs)
}

//////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////


///////////////////////////////////////////////////////////////////////////////////
/////////////////////// INPUT VALIDATION PROCESSES  ///////////////////////////////
///////////////////////////////////////////////////////////////////////////////////

//Check the input data, and convert the CDS file to a protein file if its not defined.
//However, if neither a CDS or protein file are defined, then produce an error.
//In the same vein, other required entities Same with other required entities of the pangenome data.
//
//Dependency : EMBOSS for quick CDS to Protein translation
process validate_genome_entries {
	//Input parameters for the process
	//1) storage_path  : location defined in the pangenome JSON config file, by the storage.path key
	//2) pangenome_entry : singular entry from the pangenome, representing a single genome. Contains the full content from the JSON config for that genome.
	input:
	val storage_path
	val pangenome_entry

	//Output consists of a tuple combination of
	//1) the pangenome-entry from the configuration file
	//2) the protein FASTA file path created from the CDS (or EMPTY of the pangenome already contained a protein fasta file for input genome)
	output:
	tuple val(pangenome_entry), path(custom_protein_file)

	script:
	//Check for genome entry name and whether either a CDS/protein entry are defined
	if(!pangenome_entry.name){exit 1,"ERROR: configuration issue in pangenome JSON file, missing entry 'name' in ${pangenome_entry}"}
	if(!pangenome_entry.cds && !pangenome_entry.proteins){exit 1, "ERROR: configuration issue in pangenome JSON file, requires either/both entries 'cds','protein' in ${pangenome_entry}"}

	//Check for existence of defined paths
	//If defined, we also update the CDS/protein/etc. entries to the 'full' paths in order to make downstream analyses much easier.
	//I.e. : we here resolve all the file locations, and update the data structure accordingly
	pangenome_data_path	= (pangenome_entry.directory)?"${storage_path}/${pangenome_entry.directory}":"${storage_path}"
	if(!(new File(pangenome_data_path)).exists()){exit 1, "ERROR: Cannot acces pangenome directory ${pangenome_data_path} for genome entry ${pangenome_entry.name}"}
	entry_keys	= ["cds","proteins","gff","genome"]
	for(entry_key in entry_keys){
		if(pangenome_entry[entry_key]){
			if((new File("${pangenome_entry[entry_key]}")).exists()){}	//do nothing
			else if((new File("${pangenome_data_path}/${pangenome_entry[entry_key]}")).exists()){pangenome_entry[entry_key] = "${pangenome_data_path}/${pangenome_entry[entry_key]}"}
			else{exit 1,"ERROR: Cannot locate ${entry_key} file using fixed or relative paths for genome entry ${pangenome_entry.name}"}
		}
	}

	//Now perform the check on the required existence of either the CDS or the protein FASTA file
	//IF only the CDS file exists, we need to translate it in order to get the correct input for some of the downstream analyses
	custom_protein_file		= "EMPTY"	//Will contain translated CDS data
	if(pangenome_entry.cds && !pangenome_entry.proteins){
		genome_entry_name		= pangenome_entry.name.replace(" ","_")
		custom_protein_file		= "${genome_entry_name}_proteins.fasta"
	}
	"""
	if [ "${custom_protein_file}" = "EMPTY" ]; 
	then
		touch ${custom_protein_file}
	else
		transeq -sequence ${pangenome_entry.cds} -outseq ${custom_protein_file}
	fi
	"""
}


//1) Normalize the data paths in the pangenome JSON objects: select either the provided protein FASTA file, or the customly created FASTA file based on the CDS FASTA
//2) Sets a custom 'name_ns' which is the name of the genome entry, without spaces (to reduce code duplication in future)
process normalize_genome_entries {
	//Input: tuple containing the pangenome-entry, and possibly created protein FASTA file
	input: 
	tuple val(pangenome_entry), val(custom_protein_file)

	//Normalized pangenome entry
	output:
	val(pangenome_entry)

	exec:
	//Select the correct protein file
	cpf_name	= (new File(custom_protein_file.toString())).getName()
	if(cpf_name!="EMPTY"){
		pangenome_entry.proteins	= custom_protein_file
	}
	//Set the correct name for the pangenome (without spaces)
	pangenome_entry.name_ns	= pangenome_entry.name.replace(" ","_")
}

//1) Normalize the information in the species-entry of the pangenome data object, by changing the species-name to a value without spaces
process normalize_species{
	input:
	val species_info

	output:
	val(species_info)

	exec:
	species_info.name_ns	= species_info.name.replace(" ","_")
}



