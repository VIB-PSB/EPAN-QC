<?php
/**
 * Generic PHP script to help generate the pangenome configuration JSON files.
 * If the number of genomes within a pangenome is very large, then manually creating the associated JSON files can be very laborous and time-consuming.
 * Therefore, this script can help with this task.
 */

$options	= getopt("i:o:",["input:","output:","subdir:","cds:","gff:","proteins:","genome:","species:","taxid:"]);

//Define input / output
if(!array_key_exists("input",$options) && !array_key_exists("i",$options)){print_usage("Requires -i or --input");}
if(!array_key_exists("output",$options) && !array_key_exists("o",$options)){print_usage("Requires -o or --output");}
if(!array_key_exists("species",$options)){print_usage("Requires --species");}
if(!array_key_exists("taxid",$options)){print_usage("Requires --taxid");}
$input_directory	= array_key_exists("input",$options)?$options["input"]:$options["i"];
$output_file		= array_key_exists("output",$options)?$options["output"]:$options["o"];
$species			= $options["species"];
$tax_id				= $options["taxid"];

//Ensure consistency
if(!str_ends_with($input_directory,"/")){$input_directory = $input_directory."/";}
if(array_key_exists("subdir",$options) && !str_ends_with($options["subdir"],"/")){$options["subdir"]	= $options["subdir"]."/";}

//Define data type suffixes
$data_types	= ["cds","proteins","gff","genome"];
$suffixes	= [];
foreach($data_types as $type){if(array_key_exists($type,$options)){$suffixes[$type] = $options[$type];}}
if(!array_key_exists("cds",$suffixes) && !array_key_exists("proteins",$suffixes)){print_usage("You need to have at least either --cds or --proteins option");}

//Result object
$pangenome_config	= [
	"storage"=>["path"=>$input_directory],
	"pangenome"=>[
		"species"=>["common_name"=>$species,"tax_id"=>$tax_id],
		"genomes"=>[]
	]
];

$file_names	= scandir($input_directory);
foreach($file_names as $file_name){
	if($file_name == "." || $file_name == ".."){continue;}
	$genome_entry_dir		= $input_directory.$file_name;
	if(array_key_exists("subdir",$options)){
		$genome_entry_dir	= $genome_entry_dir."/".$options["subdir"];
		if(!file_exists($genome_entry_dir)){continue;}
	}
	if(!is_dir($genome_entry_dir)){continue;}
	$genome_entry_files	= scandir($genome_entry_dir);
	
	$genome_entry		= ["cultivar"=>$file_name,"directory"=>"./".$file_name."/"];
	if(array_key_exists("subdir",$options)){$genome_entry["directory"]	= "./".$file_name."/".$options["subdir"];}
	$local_suffixes		= $suffixes;

	//PROCESSING + CHECK ORDER IS IMPORTANT !!! GENOME FASTA OFTEN HAS VERY LIMMITED SUFFIX, SO CAN MATCH OTHER FASTA FILES!
	foreach($genome_entry_files as $cf){
		if($cf == "." || $cf == ".."){continue;}
		foreach($local_suffixes as $type=>$suffix){
			if(str_ends_with($cf,$suffix)){
				$cf_path	= $genome_entry_dir.$cf;
				//$genome_entry[$type]	= $cf_path;
				$genome_entry[$type]	= $cf;
				unset($local_suffixes[$type]);
				break;
			}
		}
	}
	$pangenome_config["pangenome"]["genomes"][]	= $genome_entry;
}

file_put_contents($output_file,json_encode($pangenome_config,JSON_PRETTY_PRINT | JSON_UNESCAPED_SLASHES));


function print_usage($msg=null){
	print("Usage : php generate_pangenome_json.php [OPTIONS] \n");
	print("With OPTIONS:\n");
	print("-i, --input DIRECTORY          : Required. Use this directory to search for pangenome genomes\n");
	print("-o, --output JSON              : Required. Write the JSON data to this location\n");
	print("--species SPECIES              : Required. Common name of pangenome species\n");
	print("--taxid TAXID                  : Required. Taxonomy identifier of the pangenome\n");
	print("--subdir SUBDIR_NAME           : Optional. Pangenome data is located in fixed subdirectory. E.g. An1/v1/An1.cds.fasta  --> The v1 is a fixed subdirectory consistent over all genomes\n");
	print("--cds CDS_SUFFIX               : Optional. Indicate the suffix with which to recognize the CDS FASTA file for the pangenome\n");
	print("--proteins PROTEINS_SUFFIX     : Optional. Indicate the suffix with which to recognize the protein FASTA file for the pangenome\n");
	print("--gff GFF_SUFFIX               : Optional. Indicate the suffix with which to recognize the GFF file for the pangenome\n");
	print("--genome GENOME_SUFFIX         : Optional. Indicate the suffix with which to recognize the genome FASTA file for the pangenome\n");
	if($msg){
		print("\nERROR : $msg \n");
	}
	exit(1);
}

?>


