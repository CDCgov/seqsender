#!/usr/bin/env python3

###########################    Description    ##################################
# Functions for NCBI input/output handling
################################################################################

# Python Libraries
import pathlib
import pandas as pd
import os
import subprocess
import sys
import re
from lxml import etree
from datetime import datetime
import time
from zipfile import ZipFile
import requests
from pathlib import Path
from Bio import SeqIO
from nameparser import HumanName
from typing import Optional, Any, overload
from src.settings import NCBI_API_URL, GENBANK_REGEX_SRC, GENBANK_REGEX_CMT
# Local imports
import src.setup as setup
import src.file_handler as file_handler
import src.ncbi_handler as ncbi_handler
import src.upload_log as upload_log

# Main create function for BioSample/SRA
def create_genbank_submission(organism: str, submission_name: str, submission_dir: str, config_dict: dict[str, Any], metadata: pd.DataFrame, gff_file: Optional[str], table2asn: bool, publication_info: dict[str, str]):
	create_files(organism=organism, submission_name=submission_name, submission_dir=submission_dir, config_dict=config_dict, metadata=metadata, gff_file=gff_file, publication_info=publication_info)
	# If using Table2asn do not generate extra genbank files
	if organism not in ["FLU", "COV"] or table2asn:
		create_table2asn(submission_name=submission_name, submission_dir=submission_dir)
		return
	else:
		# If FTP upload for Genbank, create ZIP file for upload if table2asn is set to False
		create_zip(submission_name=submission_name, submission_dir=submission_dir)
	# Generate NCBI database submission xml
	xml_str = create_submission_xml(organism=organism, submission_name=submission_name, metadata=metadata, config_dict=config_dict)
	file_handler.save_xml(submission_xml=xml_str, submission_dir=submission_dir)

# Create GenBank XML
def create_submission_xml(organism: str, submission_name: str, config_dict: dict[str, Any], metadata: pd.DataFrame) -> bytes:
	# Submission XML header
	root = etree.Element("Submission")
	description = etree.SubElement(root, "Description")
	title = etree.SubElement(description, "Title")
	if "gb-title" in metadata and pd.notnull(metadata["gb-title"].iloc[0]) and metadata["gb-title"].iloc[0].strip() != "":
		title.text = metadata["gb-title"].iloc[0]
	else:
		title.text = submission_name + "-GB"
	comment = etree.SubElement(description, "Comment")
	if "gb-comment" in metadata and pd.notnull(metadata["gb-comment"].iloc[0]) and metadata["gb-comment"].iloc[0].strip() != "":
		comment.text = metadata["gb-comment"].iloc[0]
	else:
		comment.text = "GenBank Submission"
	# Description info including organization and contact info
	organization = etree.SubElement(description, "Organization", type=config_dict["Description"]["Organization"]["Type"], role=config_dict["Description"]["Organization"]["Role"])
	org_name = etree.SubElement(organization, "Name")
	org_name.text = config_dict["Description"]["Organization"]["Name"]
	if config_dict["Specified_Release_Date"]:
		release_date = etree.SubElement(description, "Hold", release_date=config_dict["Specified_Release_Date"])
	action = etree.SubElement(root, "Action")
	addfiles = etree.SubElement(action, "AddFiles", target_db="GenBank")
	file = etree.SubElement(addfiles, "File", file_path=submission_name + ".zip")
	datatype = etree.SubElement(file, "DataType")
	datatype.text = "genbank-submission-package"
	wizard = etree.SubElement(addfiles, "Attribute", name="wizard")
	if "FLU" in organism:
		wizard.text = "BankIt_influenza_api"
	elif "COV" in organism:
		wizard.text = "BankIt_SARSCoV2_api"
	if "GenBank_Auto_Remove_Failed_Samples" in config_dict and config_dict["GenBank_Auto_Remove_Failed_Samples"]:
		auto_remove = etree.SubElement(addfiles, "Attribute", name="auto_remove_failed_seqs")
		auto_remove.text = "yes"
	else:
		auto_remove = etree.SubElement(addfiles, "Attribute", name="auto_remove_failed_seqs")
		auto_remove.text = "no"
	identifier = etree.SubElement(addfiles, "Identifier")
	spuid = etree.SubElement(identifier, "SPUID")
	spuid.text = submission_name
	spuid.set("spuid_namespace", config_dict["Spuid_Namespace"])
	# Pretty print xml
	xml_str = etree.tostring(root, encoding="utf-8", pretty_print=True, xml_declaration=True)
	return xml_str

# Create a authorset file
def create_authorset(config_dict: dict[str, Any], metadata: pd.DataFrame, submission_name: str, submission_dir: str, publication_info: dict[str, str]) -> None:
	submitter_first = config_dict["Description"]["Organization"]["Submitter"]["Name"]["First"]
	submitter_last = config_dict["Description"]["Organization"]["Submitter"]["Name"]["Last"]
	submitter_email = config_dict["Description"]["Organization"]["Submitter"]["Email"]
	if config_dict["Description"]["Organization"]["Submitter"]["Alt_Email"]:
		alt_submitter_email = config_dict["Description"]["Organization"]["Submitter"]["Alt_Email"]
	else:
		alt_submitter_email = None
	affil = config_dict["Description"]["Organization"]["Address"]["Affil"]
	div = config_dict["Description"]["Organization"]["Address"]["Div"]
	publication_title = publication_info["Reference_Title"]
	publication_status = publication_info["Publication_Status"]
	pubmed_id = (publication_info.get("Publication_PubMed_ID") or "")
	journal_title = (publication_info.get("Journal_Title") or "")
	publication_year = (publication_info.get("Publication_Year") or "")
	publication_volume = (publication_info.get("Publication_Volume") or "")
	publication_issue = (publication_info.get("Publication_Issue") or "")
	publication_pages = (publication_info.get("Publication_Pages") or "")
	street = config_dict["Description"]["Organization"]["Address"]["Street"]
	city = config_dict["Description"]["Organization"]["Address"]["City"]
	sub = config_dict["Description"]["Organization"]["Address"]["Sub"]
	country = config_dict["Description"]["Organization"]["Address"]["Country"]
	email = config_dict["Description"]["Organization"]["Address"]["Email"]
	if config_dict["Description"]["Organization"]["Address"]["Phone"]:
		phone = config_dict["Description"]["Organization"]["Address"]["Phone"]
	else:
		phone = None
	zip_code = str(config_dict["Description"]["Organization"]["Address"]["Postal_Code"])
	# Create authorset file
	with open(os.path.join(submission_dir, "authorset.sbt"), "w+") as f:
		f.write("Submit-block ::= {\n")
		f.write("  contact {\n")
		f.write("    contact {\n")
		f.write("      name name {\n")
		f.write("        last \"" + submitter_last + "\",\n")
		f.write("        first \"" + submitter_first + "\"\n")
		f.write("      },\n")
		f.write("      affil std {\n")
		f.write("        affil \""+ affil + "\",\n")
		f.write("        div \"" + div + "\",\n")
		f.write("        city \"" + city + "\",\n")
		f.write("        sub \"" + sub + "\",\n")
		f.write("        country \"" + country + "\",\n")
		f.write("        street \"" + street + "\",\n")
		f.write("        email \"" + email + "\",\n")
		if phone is not None and phone.strip() != "":
			f.write("        phone \"" + phone + "\",\n")
		f.write("        postal-code \"" + zip_code + "\"\n")
		f.write("      }\n")
		f.write("    }\n")
		f.write("  },\n")
		f.write("  cit {\n")
		f.write("    authors {\n")
		f.write("      names std {\n")
		# If semi-colon in authors string, that is default delim
		if ";" in metadata["authors"].unique()[0]:
			author_delim = ";"
		# If no semi-colon in authors string, attempt comma
		elif "," in metadata["authors"].unique()[0]:
			author_delim = ","
			print("Warning: Metadata 'authors' field is not using a semi-colon ';' to separate individual names. Comma was detected instead and is being used to separate individual names. If this causes issues, separate each name with a semi-colon instead.", file = sys.stderr)
		# Default delim is semi-colon
		else:
			author_delim = ";"
		authors = [HumanName(x.strip()) for x in metadata["authors"].unique()[0].split(author_delim) if x.strip() != ""]
		total_names = len(authors)
		for index, name in enumerate(authors, start = 1):
			f.write("        {\n")
			f.write("          name name {\n")
			f.write("            last \"" + name.last + "\",\n")
			f.write("            first \"" + name.first + "\"")
			if name.middle != "":
				f.write(",\n            middle \"" + name.middle + "\"")
			if name.suffix != "":
				f.write(",\n            suffix \"" + name.suffix + "\"")
			if name.title != "":
				f.write(",\n            title \"" + name.title + "\"")
			f.write("\n          }\n")
			if index == total_names:
				f.write("        }\n")
			else:
				f.write("        },\n")
		f.write("      },\n")
		f.write("      affil std {\n")
		f.write("        affil \"" + affil + "\",\n")
		f.write("        div \"" + div + "\",\n")
		f.write("        city \"" + city + "\",\n")
		f.write("        sub \"" + sub + "\",\n")
		f.write("        country \"" + country + "\",\n")
		f.write("        street \"" + street + "\",\n")
		f.write("        postal-code \"" + zip_code + "\"\n")
		f.write("      }\n")
		f.write("    }\n")
		f.write("  },\n")
		f.write("  subtype new\n")
		f.write("}\n")
		f.write("Seqdesc ::= pub {\n")
		f.write("  pub {\n")
		if pubmed_id and publication_status == "Published":
			f.write("    pmid " + pubmed_id + "\n")
			f.write("  }\n")
			f.write("}\n")
		elif publication_status in ["Published", "In-press"]:
			f.write("    article {\n")
			f.write("      title {\n")
			f.write("        name \"" + publication_title + "\"\n")
			f.write("      },\n")
			f.write("      authors {\n")
			f.write("        names std {\n")
			if "pub_authors" in metadata and pd.isna(metadata["pub_authors"].unique()[0]) != True:
				pub_authors = "pub_authors"
			else:
				pub_authors = "authors"
			# If semi-colon in authors string, that is default delim
			if ";" in metadata[pub_authors].unique()[0]:
				author_delim = ";"
			# If no semi-colon in authors string, attempt comma
			elif "," in metadata[pub_authors].unique()[0]:
				author_delim = ","
				print(f"Warning: Metadata '{pub_authors}' field is not using a semi-colon ';' to separate individual names. Comma was detected instead and is being used to separate individual names. If this causes issues, separate each name with a semi-colon instead.", file = sys.stderr)
			# Default delim is semi-colon
			else:
				author_delim = ";"
			authors = [HumanName(x.strip()) for x in metadata[pub_authors].unique()[0].split(author_delim) if x.strip() != ""]
			for index, name in enumerate(authors, start = 1):
				f.write("          {\n")
				f.write("            name name {\n")
				f.write("              last \"" + name.last + "\",\n")
				f.write("              first \"" + name.first + "\"")
				if name.middle != "":
					f.write(",\n              middle \"" + name.middle + "\"")
				if name.suffix != "":
					f.write(",\n              suffix \"" + name.suffix + "\"")
				if name.title != "":
					f.write(",\n              title \"" + name.title + "\"")
				f.write("\n            }\n")
				if index == total_names:
					f.write("          }\n")
				else:
					f.write("          },\n")
			f.write("        }\n")
			f.write("      },\n")
			f.write("      from journal {\n")
			f.write("        title {\n")
			f.write("          jta \"" + journal_title + "\"\n")
			f.write("        },\n")
			f.write("        imp {\n")
			f.write("          date std {\n")
			f.write("            year " + publication_year + "\n")
			f.write("          },\n")
			f.write("          volume \"" + publication_volume + "\",\n")
			f.write("          issue \"" + publication_issue + "\",\n")
			f.write("          pages \"" + publication_pages + "\"")
			if publication_status == "In-press":
				# Add comma to publication_pages and add in-press field
				f.write(",\n          prepub in-press\n")
			else:
				f.write("\n")
			f.write("        }\n")
			f.write("      }\n")
			f.write("    }\n")
			f.write("  }\n")
			f.write("}\n")
		elif publication_status == "Unpublished":
			f.write("    gen {\n")
			f.write("      cit \"" + publication_status + "\",\n")
			f.write("      authors {\n")
			f.write("        names std {\n")
			authors = [HumanName(x.strip()) for x in metadata["authors"].unique()[0].split(author_delim) if x.strip() != ""]
			for index, name in enumerate(authors, start = 1):
				f.write("          {\n")
				f.write("            name name {\n")
				f.write("              last \"" + name.last + "\",\n")
				f.write("              first \"" + name.first + "\"")
				if name.middle != "":
					f.write(",\n              middle \"" + name.middle + "\"")
				if name.suffix != "":
					f.write(",\n              suffix \"" + name.suffix + "\"")
				if name.title != "":
					f.write(",\n              title \"" + name.title + "\"")
				f.write("\n            }\n")
				if index == total_names:
					f.write("          }\n")
				else:
					f.write("          },\n")
			f.write("        }\n")
			f.write("      },\n")
			f.write("      title \"" + publication_title + "\"\n")
			f.write("    }\n")
			f.write("  }\n")
			f.write("}\n")
		else:
			print("Error: Unable to determine correct Publication Status. Should be either: 'Published', 'In-press', 'Unpublished'.", file=sys.stderr)
			sys.exit(1)
		if alt_submitter_email is not None and alt_submitter_email.strip() != "":
			f.write("Seqdesc ::= user {\n")
			f.write("  type str \"Submission\",\n")
			f.write("  data {\n")
			f.write("    {\n")
			f.write("      label str \"AdditionalComment\",\n")
			f.write("      data str \"ALT EMAIL: " + alt_submitter_email + "\"\n")
			f.write("    }\n")
			f.write("  }\n")
			f.write("}\n")
		if "bioproject" in metadata.columns and pd.notna(metadata["bioproject"].iloc[0]) and metadata["bioproject"].iloc[0].strip():
			f.write("Seqdesc ::= user {\n")
			f.write("  type str \"DBLink\",\n")
			f.write("  data {\n")
			f.write("    {\n")
			f.write("      label str \"BioProject\",\n")
			f.write("      num 1,\n")
			f.write("      data strs {\n")
			f.write("        \"" + metadata["bioproject"].iloc[0].strip() + "\"\n")
			f.write("      }\n")
			f.write("    }\n")
			f.write("  }\n")
			f.write("}\n")
		f.write("Seqdesc ::= user {\n")
		f.write("  type str \"Submission\",\n")
		f.write("  data {\n")
		f.write("    {\n")
		f.write("      label str \"AdditionalComment\",\n")
		f.write("      data str \"Submission Title: " + submission_name + "\"\n")
		f.write("    }\n")
		f.write("  }\n")
		f.write("}\n")

# Create a zip file for genbank submission
def create_files(organism: str, config_dict: dict[str, Any], metadata: pd.DataFrame, submission_name: str, submission_dir: str, gff_file: Optional[str], publication_info: dict[str, Any]) -> None:
	# Drop submission xml columns
	metadata = metadata.drop(columns=["gb-title", "gb-comment"], errors="ignore")
	# Create authorset file
	create_authorset(config_dict=config_dict, metadata=metadata, submission_name=submission_name, submission_dir=submission_dir, publication_info=publication_info)
	file_handler.create_fasta(database="GENBANK", metadata=metadata, submission_dir=submission_dir, config_dict=config_dict)
	# Retrieve the source df"
	source_df = metadata.filter(regex=GENBANK_REGEX_SRC).copy()
	source_df.columns = source_df.columns.str.replace("src-","").str.strip()
	source_df = source_df.rename(columns = {"gb-sample_name":"Sequence_ID", "collection_date":"Collection_date"})
	# Add BioProject if available
	if "bioproject" in source_df:
		source_df = source_df.rename(columns={"bioproject": "BioProject"})
	# Make sure Sequence_ID stays in first column
	shift_col = source_df.pop("Sequence_ID")
	source_df.insert(0, "Sequence_ID", shift_col)
	file_handler.save_csv(df=source_df, file_path=submission_dir, file_name="source.src", sep="\t")
	# Retrieve Structured Comment df
	comment_df = metadata.filter(regex="^cmt-")
	if not comment_df.empty:
		comment_df = metadata.filter(regex=GENBANK_REGEX_CMT).copy()
		comment_df.columns = comment_df.columns.str.replace("cmt-", "").str.strip()
		comment_df = comment_df.rename(columns = {"gb-sample_name": "SeqID"})
		columns_no_prefix_suffix = list(filter(lambda x: (x not in ["SeqID", "StructuredCommentPrefix", "StructuredCommentSuffix"])==True, comment_df.columns))
		ordered_columns = ["SeqID", "StructuredCommentPrefix"] + columns_no_prefix_suffix + ["StructuredCommentSuffix"]
		comment_df = comment_df.reindex(columns=ordered_columns)
		file_handler.save_csv(df=comment_df, file_path=submission_dir, file_name="comment.cmt", sep="\t")
	if gff_file:
		file_handler.copy_file(source = gff_file, destination = os.path.join(submission_dir, f"{submission_name}.gff"))

# Create a zip file for genbank submission
def create_zip(submission_name: str, submission_dir: str) -> None:
	with ZipFile(os.path.join(submission_dir, submission_name + ".zip"), 'w') as zip:
		zip.write(os.path.join(submission_dir, "authorset.sbt"), "authorset.sbt")
		zip.write(os.path.join(submission_dir, "sequence.fsa"), "sequence.fsa")
		zip.write(os.path.join(submission_dir, "source.src"), "source.src")
		if os.path.isfile(os.path.join(submission_dir, "comment.cmt")):
			zip.write(os.path.join(submission_dir, "comment.cmt"), "comment.cmt")
	# Waiting for the zip file to write
	while not os.path.isfile(os.path.join(submission_dir, submission_name + ".zip")):
		time.sleep(10)

# Run Table2asn to generate sqn file for submission
def create_table2asn(submission_name: str, submission_dir: str) -> str:
	# Create a temp file to store the downloaded table2asn
	table2asn_dir = "/tmp/table2asn"
	table2asn_path = "/tmp/table2asn/table2asn"
	# Download the table2asn
	if os.path.isfile(table2asn_path) is False:
		print("Downloading Table2asn.")
		setup.download_table2asn(table2asn_dir=table2asn_dir)
	# Command to generate table2asn submission file
	command = [table2asn_path, "-V","vb","-a","s","-t", os.path.join(submission_dir, "authorset.sbt"), "-i", os.path.join(submission_dir, "sequence.fsa"), "-src-file", os.path.join(submission_dir, "source.src"), "-o", os.path.join(submission_dir, submission_name + ".sqn")]
	if os.path.isfile(os.path.join(submission_dir, "comment.cmt")):
		command.append("-w")
		command.append( os.path.join(submission_dir, "comment.cmt"))
	if os.path.isfile(os.path.join(submission_dir, f"{submission_name}.gff")):
		command.append("-f")
		command.append(os.path.join(submission_dir, f"{submission_name}.gff"))
	print("Running Table2asn.")
	proc = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.PIPE, cwd = os.path.join(os.path.dirname(os.path.abspath(__file__))))
	if proc.returncode != 0:
		print("Table2asn-Error", file=sys.stderr)
		print(proc.stdout)
		print(proc.stderr, file=sys.stderr)
		sys.exit(1)
	print("Validating Table2asn submission.")
	validation_file = os.path.join(submission_dir, submission_name + ".val")
	submission_id = check_table2asn_submission(validation_file=validation_file)
	return submission_id

# Check table2asn validation information
def check_table2asn_submission(validation_file: str) -> str:
	# Check if validation file exists
	if os.path.isfile(validation_file) == False:
		return "ERROR"
	empty_file = True
	# If submission has errors reject
	with open(validation_file, "r") as file:
		for line in file:
			if line.strip():
				empty_file = False
			if "error:" in line.lower():
				print("Submission has errors after running Table2asn.", file=sys.stderr)
				print("Resolve issues labeled \"Error:\" in table2asn validation file.", file=sys.stderr)
				print(F"Validation file: {validation_file}", file=sys.stderr)
				return "ERROR"
	if empty_file:
		return "ERROR"
	return "VALIDATED"

# Convert AccessionReport.tsv into format for report status file and update submission status report
def accession_report_to_status_report(submission_dir: str, accession_report_df: pd.DataFrame):
	accession_report_df = accession_report_df.rename(columns={"Sequence ID":"gb-sample_name", "#Accession":"genbank_accession", "Release Date":"genbank_message"})
	accession_report_df["genbank_status"] = "PROCESSED"
	accession_report_df = accession_report_df[["gb-sample_name", "genbank_status", "genbank_accession", "genbank_message"]]
	upload_log.update_submission_status_csv(submission_dir=submission_dir, update_database="GENBANK", update_df=accession_report_df)

def process_genbank_report(report_file: str, submission_dir: str) -> tuple[str, str]:
	report_dict, submission_status, submission_id = ncbi_handler.process_report_header(report_file=report_file)
	try:
		if report_dict["SubmissionStatus"]["Action"]["@status"] == "processed-ok":
			try:
				for item in report_dict["SubmissionStatus"]["Action"]["Response"]:
					if "File" in item:
						filename_dict = item["File"]
						break
				for file in filename_dict:
					file_name = file["@file_path"]
					file_path = file["@file_id"]
					r = requests.get(NCBI_API_URL.replace("FILE_ID", file_path), allow_redirects=True)
					open(os.path.join(submission_dir, file_name), 'wb').write(r.content)
					# Waiting for the file to write
					while not os.path.exists(os.path.join(submission_dir, file_name)):
						time.sleep(10)
					if file_name == "AccessionReport.tsv":
						accession_report_df = file_handler.load_csv(file_path=os.path.join(submission_dir, file_name), sep="\t")
						accession_report_to_status_report(submission_dir=submission_dir, accession_report_df=accession_report_df)
			except:
				pass
	except:
		pass
	return submission_status, submission_id

# Check if it has BioSample and BioProject accession number (update status report)
def update_genbank_files(linking_databases: dict[str, bool], organism: str, submission_dir: str, config_dict: dict[str, Any]) -> None:
	# Read in the submission status report
	submission_status_file = os.path.join(os.path.split(submission_dir)[0], "submission_status_report.csv")
	submission_status_df = file_handler.load_csv(submission_status_file)
	# Read in genbank source file
	if os.path.isfile(os.path.join(submission_dir, "source.src")):
		source_df = file_handler.load_csv(file_path=os.path.join(submission_dir, "source.src"), sep="\t")
	else:
		print("Error: submission source file does not exist at "+os.path.join(submission_dir, "source.src"), file=sys.stderr)
		sys.exit(1)
	# Retrieve accession info
	src_accessions: dict[str, Any] = dict()
	# Pull accessions only if field has valid info
	if (linking_databases["BIOSAMPLE"] == True) and ("biosample_accession" in submission_status_df) and (submission_status_df["biosample_accession"].isna().all() == False):
		src_accessions["biosample_accession"] = "BioSample"
	if (linking_databases["SRA"] == True) and ("sra_accession" in submission_status_df) and (submission_status_df["sra_accession"].isna().all() == False):
		src_accessions["sra_accession"] = "SRA"
	# Update NCBI accessions for source df and fasta file
	if len(src_accessions) > 0:
		# If accession columns exist drop to overwrite
		source_df = source_df.drop(columns=src_accessions.values(), errors="ignore")
		src_accessions["gb-sample_name"] = "Sequence_ID"
		# Merge and rewrite source file
		src_accessions_df = submission_status_df[src_accessions.keys()].copy()
		src_accessions_df = src_accessions_df.rename(columns=src_accessions)
		source_df = pd.merge(source_df, src_accessions_df, how="left", on="Sequence_ID")
		file_handler.save_csv(df=source_df, file_path=submission_dir, file_name="source.src", sep="\t")
		if os.path.isfile(os.path.join(submission_dir, "sequence.fsa")) and "Add_Definition_Line_Accessions" in config_dict and config_dict["Add_Definition_Line_Accessions"] == True:
			records = []
			for seq in SeqIO.parse(os.path.join(submission_dir, "sequence.fsa"), "fasta"):
				seq_name = seq.id
				if "BioSample" in source_df:
					biosample_accession = source_df.loc[source_df["Sequence_ID"] == seq_name, "BioSample"].iloc[0]
					if biosample_accession.strip():
						biosample_accession = "[BioSample=" + biosample_accession + "]"
					else:
						biosample_accession = ""
				else:
					biosample_accession = ""
				if "SRA" in source_df:
					sra_accession = source_df.loc[source_df["Sequence_ID"] == seq_name, "SRA"].iloc[0]
					if sra_accession.strip():
						sra_accession = "[SRA=" + sra_accession + "]"
					else:
						sra_accession = ""
				else:
					sra_accession = ""
				# Remove potential duplicate fasta def lines
				cleaned_description = re.sub(r"\[(BioSample|SRA)[^\]]*\]", "", seq.description)
				complete_description = f"{cleaned_description} {biosample_accession} {sra_accession}"
				# Remove duplicate spaces from fasta def line
				seq.description = " ".join(complete_description.split())
				records.append(seq)
			try:
				with open(os.path.join(submission_dir, "sequence.fsa"), "w+") as f:
					SeqIO.write(records, f, "fasta")
			except PermissionError as e:
				print(f"Error: Permission error when trying to save 'sequence.fsa' to path: {submission_dir}", file=sys.stderr)
				print(e, file=sys.stderr)
				sys.exit(1)
			except Exception as e:
				print(f"Error: An unexpected error occurred when trying to save 'sequence.fsa' to path: {submission_dir}", file=sys.stderr)
				print(e, file=sys.stderr)
				sys.exit(1)
