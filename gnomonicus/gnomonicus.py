#!/usr/bin/python3
"""gnomonicus is a script which links together the functions defined in gnomonicus.py as a CLI script to
produce variants, mutations and an antibiogram from a minos VCF, reference genome and a resistance
catalogue
"""

import argparse
import json
import logging
import os
import time

import grumpy
import pandas as pd
import piezo

import gnomonicus
from gnomonicus import (
    populateEffects,
    populateMutations,
    populateVariants,
    saveJSON,
)


def main():
    start = time.time()
    # Argparser setup
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "-v",
        "--version",
        action="version",
        version=f"gnomonicus {gnomonicus.__version__}",
    )
    parser.add_argument(
        "--vcf_file", required=False, default=None, help="the path to a single VCF file"
    )
    parser.add_argument(
        "--genome_object",
        required=False,
        default=None,
        help="the path to a genbank file",
    )
    parser.add_argument(
        "--supplementary-genbank",
        required=False,
        default=None,
        help="The path to a supplementary genbank file of an annotated assembly. This is used for calling gene presence mutations.",
    )
    parser.add_argument(
        "--mykrobe",
        required=False,
        default=None,
        help="The path to a Mykrobe JSON file. This is used for calling lineage resistances.",
    )
    parser.add_argument(
        "--catalogue_file",
        default=None,
        required=False,
        nargs="+",
        help="the path to the resistance catalogue",
    )
    parser.add_argument(
        "--ignore_vcf_filter",
        action="store_true",
        default=False,
        help="whether to ignore the FILTER field in the vcf (e.g. necessary for some versions of Clockwork VCFs)",
    )
    parser.add_argument(
        "--output_dir",
        required=False,
        default=".",
        help="Directory to save output files to. Defaults to wherever the script is run from.",
    )
    parser.add_argument(
        "--json",
        required=False,
        action="store_true",
        default=False,
        help="Flag to create a single JSON output as well as the CSVs",
    )
    parser.add_argument(
        "--json_resistance_genes_only",
        required=False,
        action="store_true",
        default=False,
        help="Flag to filter the JSON output to only include genes present in the resistance catalogue",
    )
    parser.add_argument(
        "--csvs",
        required=False,
        nargs="+",
        help="Types of CSV to produce. Accepted values are [variants, mutations, effects, predictions, all]. `all` produces all of the CSVs",
    )
    parser.add_argument(
        "--parquet",
        required=False,
        action="store_true",
        default=False,
        help="Flag to create CSV outputs in parquet file format instead.",
    )
    parser.add_argument(
        "--debug",
        default=False,
        action="store_true",
        help="Whether to log debugging messages to the log. Defaults to False",
    )
    parser.add_argument(
        "--resistance_genes",
        required=False,
        default=False,
        action="store_true",
        help="Flag to filter mutations and variants to only include genes present in the resistance catalogue",
    )
    parser.add_argument(
        "--min_dp",
        type=int,
        required=True,
        default=None,
        help="Minimum depth for a variant to be considered in the VCF. Below this value, rows are interpreted as null calls.",
    )
    options = parser.parse_args()

    options.output_dir = os.path.realpath(options.output_dir)

    # Make the output directory if it doesn't already exist
    os.makedirs(options.output_dir, exist_ok=True)

    # Get the stem of the VCF filename for use as a unique ID
    if options.vcf_file is not None:
        vcfStem = os.path.split(options.vcf_file)[-1].replace(".vcf", "")
    elif options.supplementary_genbank is not None:
        vcfStem = os.path.split(options.supplementary_genbank)[-1].replace(".gbk", "")
    else:
        # We require at least 1 of the VCF or supplementary genbank to be provided, so this should never happen
        # Throws an error further down if this is the case with extra checks.
        vcfStem = "gnomonicus"

    # Logging setup
    if options.debug:
        LOG_LEVEL = logging.DEBUG
    else:
        LOG_LEVEL = logging.WARNING
    logging.basicConfig(
        filename=os.path.join(options.output_dir, f"{vcfStem}.gnomonicus.log"),
        filemode="w",
        format="%(asctime)s -  %(levelname)s - %(message)s",
        datefmt="%d-%b-%y %H:%M:%S",
        level=LOG_LEVEL,
    )
    logging.info(f"gnomonicus starting with output directory {options.output_dir}")

    # Figure out which CSVs should be produced
    if options.csvs is None:
        make_variants_csv = False
        make_mutations_csv = False
        make_effects_csv = False
        make_prediction_csv = False
    elif "all" in options.csvs:
        make_variants_csv = True
        make_mutations_csv = True
        make_effects_csv = True
        make_prediction_csv = True
    else:
        make_variants_csv = "variants" in options.csvs
        make_mutations_csv = "mutations" in options.csvs
        make_effects_csv = "effects" in options.csvs
        make_prediction_csv = "predictions" in options.csvs

    if options.csvs is None and options.json is False:
        # No files will be created so warn the user
        print(
            "[WARNING]: No outputs selected. No files will be created. For help, try `gnomonicus --help`"
        )
        logging.warning("No outputs selected. No files will be created")
        return

    # Get reference genome
    if options.genome_object is None and options.supplementary_genbank is None:
        logging.error(
            "No reference genome provided. Please provide a genbank file with --genome_object or --supplementary-genbank"
        )
        raise Exception(  # noqa: TRY002
            "No reference genome provided. Please provide a genbank file with --genome_object or --supplementary-genbank"
        )

    if options.genome_object is not None and options.vcf_file is None:
        logging.error("No VCF file provided. Please provide a VCF file with --vcf_file")
        raise Exception(  # noqa: TRY002
            "No VCF file provided. Please provide a VCF file with --vcf_file"
        )

    if options.vcf_file is not None and options.genome_object is None:
        logging.error(
            "No reference genome provided. Please provide a genbank file with --genome_object"
        )
        raise Exception(  # noqa: TRY002
            "No reference genome provided. Please provide a genbank file with --genome_object"
        )

    references = []
    if options.genome_object is not None:
        references = grumpy.parse_genbank(options.genome_object)

    supplementary_genomes = []
    if options.supplementary_genbank is not None:
        supplementary_genomes = grumpy.parse_genbank(options.supplementary_genbank)

    if options.mykrobe:
        # mykrobe_json = json.load(open(options.mykrobe))
        table = pd.read_csv(options.mykrobe)
        species = table[table["ENA_RUN_ACCESSION"] == vcfStem]["SPECIES"].values[0]
        species = species.replace("M. ", "Mycobacterium_")
        lineage = table[table["ENA_RUN_ACCESSION"] == vcfStem]["LINEAGE"].values[0]
        mykrobe_json = {
            "species": {
                species: {},
            },
            "lineage": {
                "lineage": [
                    lineage
                ]
            }
        }
    else:
        mykrobe_json = None

    logging.debug("Loaded reference genome")

    # Build the mutated genome
    if options.vcf_file is None:
        vcf = None
        logging.info("No VCF file provided, using supplementary genbank for gene rules")
    else:
        vcf = grumpy.VCFFile(
            options.vcf_file,
            options.ignore_vcf_filter,
            options.min_dp,
        )

    # Get resistance catalogue
    if options.catalogue_file is not None:
        resistanceCatalogue = [
            piezo.ResistanceCatalogue(
                catalogue, prediction_subset_only=options.resistance_genes
            )
            for catalogue in options.catalogue_file
        ]
        logging.debug("Loaded resistance catalogue")
        minor_types = [
            gnomonicus.get_minority_population_type([catalogue])
            for catalogue in resistanceCatalogue
        ]
        minor_type = minor_types[0]
    else:
        resistanceCatalogue = None
        logging.info(
            "No resistance catalogue provided, producing variants and mutations only"
        )
        # Default to COV if no resistance catalogue is provided
        minor_type = grumpy.MinorType.COV

    if options.vcf_file is None:
        samples = []
    else:
        samples = [grumpy.mutate(ref, vcf) for ref in references]
        logging.debug("Applied the VCF to the reference")

    # Get the GenomeDifference for extracting genome level mutations
    diffs = [
        grumpy.GenomeDifference(reference, sample, minor_type)
        for reference, sample in zip(references, samples)
    ]
    logging.debug("Got the genome difference")

    # Get the variations and mutations
    variants = populateVariants(
        vcfStem,
        options.output_dir,
        diffs,
        make_variants_csv,
        options.resistance_genes,
        samples,
        catalogue=resistanceCatalogue,
        parquet=options.parquet,
        mykrobe=mykrobe_json,
    )
    logging.debug("Populated and saved variants.csv")

    mutations = populateMutations(
        vcfStem,
        options.output_dir,
        diffs,
        references,
        samples,
        resistanceCatalogue,
        make_mutations_csv,
        options.resistance_genes,
        supplementary_genomes,
        parquet=options.parquet,
        mykrobe=mykrobe_json,
    )
    if mutations is None:
        logging.info(
            "No mutations found - probably due to exclusively inter-gene variation or no variation.\n\t\t\t\t\t\t\t No effects.csv written"
        )
    else:
        logging.debug("Populated and saved mutatons.csv")

    # Get the effects and predictions of the mutations
    if resistanceCatalogue is not None:
        phenotypes = {}
        effects_ = []
        mutations_ = []
        for idx, catalogue in enumerate(resistanceCatalogue):
            if minor_types[idx] != minor_type:
                logging.warning(
                    f"Minor population type for catalogue {catalogue.catalogue.name} ({minor_types[idx]}) does not match the minor population type used to build the genome difference ({minor_type}). Re-running the genome difference with the correct minor population type."
                )
                diffs = [
                    grumpy.GenomeDifference(reference, sample, minor_types[idx])
                    for reference, sample in zip(references, samples)
                ]
                minor_type = minor_types[idx]
            these_effects, pheno, these_mutations = populateEffects(
                options.output_dir,
                catalogue,
                mutations,
                vcfStem,
                make_effects_csv,
                make_prediction_csv,
                references,
                make_mutations_csv=make_mutations_csv,
                append=idx > 0,
                parquet=options.parquet,
            )
            if len(resistanceCatalogue) > 1:
                # Add catalogue name to the phenotype dictionary to distinguish between catalogues
                for drug in pheno:
                    phenotypes[f"{drug} {catalogue.catalogue.name}"] = pheno[drug]
            else:
                phenotypes = pheno
            logging.debug(
                f"Populated and saved effects.csv and predictions.csv for {catalogue.catalogue.name}"
            )
            effects_.append(these_effects)
            mutations_.append(these_mutations)
        effects = pd.concat(effects_, ignore_index=True)
        mutations = pd.concat(mutations_, ignore_index=True)
    else:
        phenotypes = {}
        effects = None
        logging.info(
            "Skipped effects.csv due to lack of resistance catalogue or mutations"
        )

    # Add data to the log
    logging.info("********** Successfully completed **********")

    logging.info(f"VCF file: {options.vcf_file}")
    logging.info(f"Reference genome file: {options.genome_object}")

    if resistanceCatalogue:
        logging.info(f"Ran with {len(resistanceCatalogue)} resistance catalogue(s)")
        for idx, catalogue in enumerate(resistanceCatalogue):
            logging.info(
                f"Catalogue {idx + 1} reference genome: {catalogue.catalogue.genbank_reference}"
            )
            logging.info(f"Catalogue {idx + 1} name: {catalogue.catalogue.name}")
            logging.info(f"Catalogue {idx + 1} version: {catalogue.catalogue.version}")
            logging.info(f"Catalogue {idx + 1} grammar: {catalogue.catalogue.grammar}")
            logging.info(f"Catalogue {idx + 1} values: {catalogue.catalogue.values}")
            logging.info(f"Catalogue {idx + 1} path: {options.catalogue_file}")
    for drug in sorted(phenotypes.keys()):
        logging.info(f"{drug} {phenotypes[drug]}")
    logging.info(f"Completed in {time.time() - start}s")

    if options.json:
        logging.info(f"Saving a JSON... See {options.output_dir}/gnomonicus-out.json")
        saveJSON(
            samples,
            variants,
            mutations,
            effects,
            phenotypes,
            options.output_dir,
            vcfStem,
            resistanceCatalogue,
            gnomonicus.__version__,
            time.time() - start,
            references,
            options.vcf_file,
            options.genome_object,
            options.catalogue_file,
            resistance_genes_only=options.json_resistance_genes_only,
        )


if __name__ == "__main__":
    main()
