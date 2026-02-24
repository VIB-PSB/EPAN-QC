<?php
//Simple utility script to generate the full paths for the genome entries in a JSON pangenome configuration file
//Can be useful to quickly generate custom data files etc without having to reparse the JSON yourself.

$options	= getopt("i:t:",["input:","tag:","status"]);
if(!array_key_exists("i",$options) && !array_key_exists("input",$options)){print_usage("Missing -i/--input parameter");}
if(!array_key_exists("t",$options) && !array_key_exists("tag",$options)){print_usage("Missing -t/--tag parameter");}

$ALLOWED_TAGS	= ["proteins","gff","cds","genome"];
$input_file		= array_key_exists("i",$options)?$options["i"]:$options["input"];
$tag			= array_key_exists("t",$options)?$options["t"]:$options["tag"];
$print_status	= array_key_exists("status",$options);

if(!file_exists($input_file)){print_usage("JSON file $input_file does not exist");}
if(!in_array($tag,$ALLOWED_TAGS)){print_usage("Tag $tag is not valid");}

$json_data	= json_decode(file_get_contents($input_file),true);
//Just assume the JSON is well-defined. Too much boilerplate code otherwise

$main_path	= $json_data['storage']['path'];
foreach($json_data['pangenome']['genomes'] as $genome_entry){
	$name		= $genome_entry['name'];
	$dir		= array_key_exists("directory",$genome_entry)?$genome_entry['directory']:"";
	$content	= $genome_entry[$tag];
	$full_path	= $main_path.$dir.$content;
	$line_data	= [$name,$full_path];
	if($print_status){
		$status			= file_exists($full_path)?"PRESENT":"ABSENT";
		$line_data[]	= $status;
	}
	print(join("\t",$line_data)."\n");
}



function print_usage($msg=null){
	print("Usage : php generate_full_paths.php [OPTIONS]\n");
	print("With [OPTIONS] : \n");
	print("-i,--input <JSONFILE>              : Required. Input JSON configuration file \n");
	print("-t,--tag <proteins,gff,cds,genome> : Required. Print the paths of this tag per genome entry\n");
	print("--status                           : Optional. Print the absence/presence status of the file indicated by the tag.\n");
	print("\n");
	if(!is_null($msg)){
		print("ERROR: $msg \n");
	}
	exit(1);
}


?>