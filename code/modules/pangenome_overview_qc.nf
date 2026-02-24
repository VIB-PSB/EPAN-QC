#!/usr/bin/env nextflow

import groovy.json.JsonOutput

/*
 * Create overview content for the QC of a set of pangenomes, and a set of QC algorithms
 * The overview content is generated in both tabular and JSON format
 */
workflow pangenome_overview_qc {
	take:
		species_info				// Object containing information about the species/genus that constitutes the pangenome
		qc_outputs					// The output of one or more QC analyses. These outputs have already been postprocessed per QC type
		output_directory			// Publish directory to copy the final output to
	main:
		//Normalize the data over multiple QC types, and add species information where necessary
		organize_data(species_info,qc_outputs)
		//Write the overview in different file types
		write_output_json(species_info,organize_data.out.genomes_qc,organize_data.out.aggregated_qc,output_directory)
		write_output_tabular(species_info,organize_data.out.genomes_qc,organize_data.out.aggregated_qc,organize_data.out.qc_types,output_directory)
	emit:
		//Return the different file type paths
		json = write_output_json.out
		tab = write_output_tabular.out
}

//Write the QC output in JSON format
process write_output_json{
	publishDir "${output_directory}", mode: 'copy'

	input: 
	val species_info
	val genomes_qc
	val aggregated_qc
	path output_directory

	output:
	path result_name

	script:
	result_name		= "qc_results.${species_info.name_ns}.json"
	result_path		= "${workDir}/${result_name}"
	result_file		= file(result_path)
	result_file.text	= JsonOutput.toJson([genomes:genomes_qc,aggregated:aggregated_qc])
	"""
	mv ${result_path} .
	"""
}


//Write the QC output in tabular format
process write_output_tabular{
	publishDir "${output_directory}", mode: 'copy'

	input: 
	val species_info
	val genomes_qc
	val aggregated_qc
	val qc_types
	path output_directory

	output:
	path result_name

	script:
	result_name		= "qc_results.${species_info.name_ns}.tsv"
	result_path		= "${workDir}/${result_name}"
	result_file		= file(result_path)

	result_file.append("## Genomes QC: "+species_info.name+"\n")
	//write header for per-genome data
	result_file.append("#Name")
	for(qc_type in qc_types){
		result_file.append("\t"+qc_type+":present")
		result_file.append("\t"+qc_type+":missing")
	}
	result_file.append("\n")
	for(genome_name in genomes_qc.keySet()){
		result_file.append(genome_name)
		for(qc_type in qc_types){
			result_file.append("\t"+genomes_qc.get(genome_name).get(qc_type).get("present"))
			result_file.append("\t"+genomes_qc.get(genome_name).get(qc_type).get("missing"))
		}
		result_file.append("\n")
	}
	result_file.append("\n\n");

	result_file.append("## Aggregated QC results: "+species_info.name+"\n")
	//write header for aggregated data
	result_file.append("QC-type\tAverage\tMedian\tMinimum\tMaximum\n")
	for(qc_type in qc_types){
		ag	= aggregated_qc.get(qc_type)
		result_file.append(qc_type+"\t"+ag.get("average")+"\t"+ag.get("median")+"\t"+ag.get("minimum")+"\t"+ag.get("maximum")+"\n")
	}
	result_file.append("\n")
	"""
	mv ${result_path} .
	"""
}



//Normalize the QC outputs data
process organize_data {
	//Input are the differently run QC outputs, and species information
	input:
	val species_info
	val qc_result_files

	output:
	val(genomes_data), emit: genomes_qc
	val(aggregated_data), emit: aggregated_qc
	val(qc_types), emit: qc_types

	exec:
	qc_types		= [:]
	genomes_data	= [:]
	for(qc_result_file_path in qc_result_files){
		qc_result_data	= (file(qc_result_file_path)).text.split("\n")
		qc_type			= null
		for(qc_result_line in qc_result_data){
			if(qc_result_line.length() == 0){continue}
			if(qc_result_line.substring(0,1) == "#" && qc_result_line.indexOf("QCTYPE")==-1){continue;}
			else if(qc_result_line.substring(0,1) == "#" && qc_result_line.indexOf("QCTYPE")==1){
				qc_type = (qc_result_line.split("="))[1]
				qc_types[qc_type]	= qc_type
			}
			else{
				if(qc_type == null){continue;}	//If the QC type was not defined prior to the actual data, we skip the data entry.
				split	= qc_result_line.split("\t")
				genome_name		= split[0]
				if(!genomes_data[genome_name]){genomes_data[genome_name] = [:]}
				genomes_data[genome_name][qc_type]	= [present:Double.parseDouble(split[2]),missing:Double.parseDouble(split[3])]	//total is split[1]
			}
		}
	}
	qc_types	= qc_types.keySet()
	//Perform data aggregation, where we compute average, median, outliers etc per qc-type
	aggregated_data	= [:]
	for(qc_type in qc_types){
		//First gather the values
		values = []
		for(genome_entry in genomes_data){values.add(genome_entry.value[qc_type]["present"])}
		values.sort()
		//Compute average, etc.
		minimum = values.get(0)
		maximum = values.get(values.size()-1)
		average	= (values.size()==0)?0:values.sum()/values.size()
		median	= (values.size()==0)?0:values[values.size().intdiv(2)]	//approx, might need to extend to differentiate between even/odd sized lists
		lower_entries	= values[0..<median]
		upper_entries	= (values.size()%2==0)?values[median..-1]:values[(median+1)..-1]
		q1	= (lower_entries.size()==0)?0:lower_entries[lower_entries.size().intdiv(2)]
		q3	= (upper_entries.size()==0)?0:upper_entries[upper_entries.size().intdiv(2)]
		aggregated_data[qc_type]	= [average:average,median:median,q1:q1,q3:q3,minimum:minimum,maximum:maximum]
	}
}