#!/usr/bin/env python3

# external packages (install e.g. with "python3 -m pip install ..."):
from strictyaml import as_document, load, Map, MapPattern, Seq, UniqueSeq, Optional, Enum, Str, Any, Datetime, Regex, NullNone, CommaSeparated as CommaSep
import pandas as pd
from pathvalidate import sanitize_filename, replace_symbol
# standard library modules:
import re
import argparse
import os
import json
from collections import defaultdict


class ValidationError(Exception):
    """Exception class for YAML validation errors"""
    pass

class OmicsMetadata:
    """Handle metadata from comparative omics (RNA-seq, proteomics) experiments"""

    ### SCHEMA DEFINITIONS ###
    # generalised list of strings:
    str_list = UniqueSeq(Str()) | CommaSep(Str())
    # "experiment" section:
    exp_schema = Map({"name": Str(),
                      "short name": Str(), # directory name for results
                      "project": Str(),
                      "contact person": Str(),
                      Optional("collaborator"): Str(),
                      "date": Datetime(),
                      "sequencing": Str(),
                      # TODO: add "sequencing ends: single/paired"?
                      Optional("provider"): Str(),
                      "Dotmatics reference": Str(),
                      Optional("species"): Str(), # TODO: add "human" as default?
                      Optional("extra"): Any()
                      })
    # "materials" section:
    mat_schema = MapPattern(Str(), Enum(["cell line", "tissue", "tumour"]) |
                            # only one option is allowed:
                            Map({Optional("cell line"):
                                 Map({Optional("name"): Str(), # TODO: allow omitting 'name'?
                                      Optional("tissue"): Str(),
                                      Optional("extra"): Any()
                                      }),
                                 Optional("tissue"):
                                 Map({Optional("tissue"): Str(), # TODO: allow omitting 'tissue'?
                                      Optional("extra"): Any()
                                      }),
                                 Optional("tumour"):
                                 Map({Optional("primary disease"): Str(), # TODO: allow omitting this?
                                      Optional("disease subtype"): Str(),
                                      Optional("tissue"): Str(),
                                      Optional("extra"): Any()})
                                 }))
    # compound ("inhibitor" or "activator") entry:
    cpd_schema = Map({"target gene": Str(), # TODO: CommaSep for multiple genes?
                      Optional("name"): Str(),
                      # Domatics ref.: "formatted batch ID" of compound
                      Optional("Dotmatics reference"): Regex("STM[0-9]{8}-[0-9]{2}-[0-9]{3}"),
                      Optional("dose"): Str(),
                      Optional("time point"): Str(),
                      Optional("extra"): Any()
                      })
    # genetic perturbation ("knock-down", "overexpression") entry:
    gen_schema = Map({"target gene": Str(), # TODO: CommaSep for multiple genes?
                      Optional("type"): Str(), # e.g. CRISPR, siRNA
                      Optional("name"): Str(), # e.g. brand/product used
                      Optional("concentration"): Str(),
                      Optional("time point"): Str(),
                      Optional("extra"): Any()
                      })
    # other (untargeted) treatment entry:
    unt_schema = Map({Optional("name"): Str(),
                      Optional("concentration"): Str(),
                      Optional("time point"): Str(),
                      Optional("extra"): Any()
                      })
    # "treatments" section:
    tmt_schema = MapPattern(Str(), Enum(["untargeted"]) |
                            # only one option is allowed:
                            Map({Optional("inhibitor"): cpd_schema,
                                 Optional("activator"): cpd_schema,
                                 Optional("knock-down"): gen_schema,
                                 Optional("overexpression"): gen_schema,
                                 Optional("untargeted"): unt_schema,
                                 }))
    # "samples" entry (biological replicate):
    samp_schema = MapPattern(Str(), str_list |
                             Map({"replicates": str_list, # filenames (technical reps.) go here
                                  Optional("label"): Str(),
                                  Optional("extra"): Any()
                                  }))
    # "conditions" entry:
    cond_schema = MapPattern(Str(),
                             Map({"material": Str(),
                                  Optional("treatments"): NullNone() | str_list,
                                  "samples": str_list | samp_schema,
                                  Optional("extra"): Any()
                                  }))
    # "comparisons" entry:
    comp_schema = Seq(Map({"treatment": str_list |
                           Map({"name": Str(),
                                Optional("exclude samples"): str_list,
                                Optional("extra"): Any()
                                }),
                           "control": Str() |
                           Map({"name": Str(),
                                Optional("exclude samples"): str_list,
                                Optional("extra"): Any()
                                }),
                           Optional("path"): Str(),
                           Optional("extra"): Any()
                           }))
    # full schema:
    schema = Map({"experiment": exp_schema,
                  "materials": mat_schema,
                  Optional("treatments"): tmt_schema,
                  "conditions": cond_schema,
                  Optional("comparisons"): comp_schema,
                  Optional("extra"): Any()
                  })

    def __init__(self, yaml_path):
        """Load and validate a YAML input file"""
        print("Loading", yaml_path)
        with open(yaml_path) as source:
            yaml = load(source.read(), self.schema)
            self._data = yaml.data
            # validate materials:
            primary_attrib = {"cell line": "name",
                              "tissue": "tissue",
                              "tumour": "primary disease"}
            for key, value in self._data["materials"].items():
                if type(value) is str: # short form -> transform to dict
                    self._data["materials"][key] = \
                        self.transform_to_dict(key, value, primary_attrib[value])
                elif len(value) > 1:
                    raise ValidationError(f"each definition in 'materials' may only contain one entry; found {len(value)} entries for material '{key}'")
            materials = self._data["materials"].keys()
            # validate treatments:
            if "treatments" in self._data:
                for key, value in self._data["treatments"].items():
                    if value == "untargeted": # short form -> transform to dict
                        self._data["treatments"][key] = \
                            self.transform_to_dict(key, value, "name")
                    elif len(value) > 1:
                        raise ValidationError(f"each definition in 'treatments' may only contain one entry; found {len(value)} entries for treatment '{key}'")
                treatments = self._data["treatments"].keys()
            else:
                treatments = []
            # validate conditions:
            for cond in yaml["conditions"].values():
                cond["material"].revalidate(Enum(materials))
                if ("treatments" in cond) and (cond["treatments"].data is not None):
                    self.validate_str_list(cond["treatments"], treatments)
            for key, value in self._data["conditions"].items():
                if type(value["samples"]) is list: # list of strings? -> make dict of lists
                    value["samples"] = {x: [x] for x in value["samples"]}
                # undo "shortcut" for filenames/replicates:
                for sample_key, sample_value in value["samples"].items():
                    value["samples"][sample_key] = self.ensure_dict(sample_value, "replicates")
                self._data["conditions"][key]["samples"] = value["samples"]
            conditions = self._data["conditions"].keys()
            # check for duplicate filenames:
            file_counts = defaultdict(int) # dict with default value 0
            for cond in self._data["conditions"].values():
                for sample in cond["samples"].values():
                    for rep in sample["replicates"]:
                        file_counts[rep] += 1
            duplicates = [k for k, v in file_counts.items() if v > 1]
            if duplicates:
                raise ValidationError("duplicate replicate/filename(s) found: %s" %
                                      ", ".join(duplicates))
            # validate comparisons:
            comparisons = []
            for comp in yaml.get("comparisons", []): # section may be missing
                comp_data = comp.data # can't change 'data' attribute itself
                for key in ["treatment", "control"]:
                    part = comp[key]
                    if type(part.data) is str: # "control" only
                        part.revalidate(Enum(conditions))
                        # undo "shortcut":
                        comp_data[key] = self.ensure_dict(part.data, "name")
                    elif type(part.data) is list: # "treatment" only
                        self.validate_str_list(part, conditions)
                    else: # dict
                        part["name"].revalidate(Enum(conditions))
                        if "exclude_samples" in part:
                            cond_name = part.data["name"]
                            samples = yaml.data["conditions"][cond_name]["samples"].keys()
                            self.validate_str_list(part["exclude_samples"], samples)
                # un-collapse multiple treatments per control:
                if type(comp_data["treatment"]) is list:
                    for treatment in comp_data["treatment"]:
                        copy = comp_data.copy()
                        # undo "shortcut":
                        copy["treatment"] = self.ensure_dict(treatment, "name")
                        comparisons.append(copy)
                else: # dict
                    comparisons.append(comp_data)
            self._data["comparisons"] = comparisons
            # sanitize condition names:
            n_conditions = len(conditions)
            allowed_symbols = ["-", "+", ".", "_"]
            for condition in list(conditions):
                new_name = replace_symbol(condition, "_", allowed_symbols)
                if new_name != condition:
                    self._data["conditions"][new_name] = self._data["conditions"][condition]
                    del self._data["conditions"][condition]
            if n_conditions != len(conditions):
                raise ValidationError("replacing invalid symbols in condition names led to duplicates")
            # update condition references in "comparisons" section:
            for comparison in self._data["comparisons"]:
                for key in ["treatment", "control"]:
                    comparison[key]["name"] = replace_symbol(comparison[key]["name"], "_",
                                                             allowed_symbols)
            # TODO: error if not all conditions are referenced in comparisons
            print("Input file loaded and validated.")

    @property
    def data(self):
        """Return parsed YAML content as a Python object"""
        return self._data

    @staticmethod
    def validate_str_list(yaml, allowed):
        """Validate a string list against allowed entries"""
        if yaml.is_scalar: # CommaSeparated -> convert to Seq
            yaml = as_document(yaml.data)
        yaml.revalidate(UniqueSeq(Enum(allowed)))

    @staticmethod
    def norm_cell_line(name):
        """Normalize a cell line name (only capital letters and numbers)"""
        norm = re.sub("[^a-zA-Z0-9]", "", name)
        return norm.upper()

    @staticmethod
    def ensure_dict(element, name):
        """If 'element' is not already a dict, put it in a dict with key 'name' (otherwise return unchanged)"""
        if type(element) is not dict:
            return {name: element}
        return element

    @staticmethod
    def transform_to_dict(key, value, name):
        """Transform an entry of the short form 'key: value' (omitting default attribute 'name') to the long-form dict entry"""
        return {value: {name: key}}

    def get_files_for_condition(self, cond, excl_samples=[]):
        """Get the files associated with samples (except excluded ones) for a given condition"""
        samples = self._data["conditions"][cond]["samples"]
        # concatenate all replicates into one flat list:
        files = []
        for k, v in samples.items():
            # TODO: support exclusion of technical replicates
            if k not in excl_samples:
                files.extend(v["replicates"])
        return files

    def get_comparison_files(self):
        """Return a dictionary mapping pairs of conditions (treatment/control) to the corresponding lists of sample files"""
        result = {}
        for comp in self._data["comparisons"]:
            conditions = []
            files = []
            for key in ["treatment", "control"]:
                cond_name = comp[key]["name"]
                conditions.append(cond_name)
                excl_samples = comp[key].get("exclude samples", [])
                cond_files = self.get_files_for_condition(cond_name, excl_samples)
                files.append(cond_files)
            result[tuple(conditions)] = tuple(files)
        return result

    @staticmethod
    def add_path_elements(filename, path, file_ext=""):
        """Add directory and file extension (if missing) to a filename"""
        if not filename.endswith(file_ext):
            filename += file_ext
        return os.path.normpath(os.path.join(path, filename))

    # TODO: unify code for "export_sample_information[_all]" functions
    def export_sample_information_rnaseq(self, out_path, fq_path=".", file_ext="", paired_ends=False):
        """Export sample information to CSV file (for nf-core/rnaseq Nextflow workflow)"""
        # which samples are always excluded (for the relevant condition)?
        # TODO: support exclusion of technical replicates
        always_excluded = {}
        for comp in self._data["comparisons"]:
            for key in ["treatment", "control"]:
                cond_name = comp[key]["name"]
                excl_samples = set(comp[key].get("exclude samples", []))
                if cond_name in always_excluded:
                    always_excluded[cond_name] &= excl_samples
                else:
                    always_excluded[cond_name] = excl_samples
        # now export samples, except "always excluded" ones:
        with open(out_path, "w") as output:
            header = ["sample", "fastq_1", "fastq_2", "strandedness"]
            output.write(",".join(header) + "\n")
            for cond_name, cond_data in self._data["conditions"].items():
                sample_counter = 1
                for sample_name, sample_data in cond_data["samples"].items():
                    if sample_name in always_excluded[cond_name]:
                        continue
                    # multiple technical replicates use the same sample name:
                    sample_name = cond_name + "_R" + str(sample_counter)
                    for rep in sample_data["replicates"]:
                        if paired_ends:
                            fastq_1 = self.add_path_elements(rep + "_1", fq_path, file_ext)
                            fastq_2 = self.add_path_elements(rep + "_2", fq_path, file_ext)
                        else:
                            fastq_1 = self.add_path_elements(rep, fq_path, file_ext)
                            fastq_2 = ""
                        line = [sample_name, fastq_1, fastq_2, "unstranded"]
                        output.write(",".join(line) + "\n")
                    sample_counter += 1
        print("Output file written:", out_path)

    def export_sample_information_deseq2(self, out_path, fq_path=".", file_ext=""):
        """Export sample information to CSV files (for DESeq2 analysis)"""
        files = self.get_comparison_files()
        if not files:
            raise ValidationError("no comparisons specified in input file")
        controls = set([control for _, control in files.keys()])
        # create output directory if it doesn't exist:
        os.makedirs(os.path.normpath(out_path), exist_ok=True)
        # make sure the control names would be valid in filenames:
        sanitized = [sanitize_filename(c, check_reserved=False) for c in controls]
        # sanitizing may cause duplicate names - check now and handle later:
        all_unique = len(controls) == len(set(sanitized))
        for i, (c, s) in enumerate(zip(controls, sanitized)):
            control_info = []
            treatment_info = []
            for (key1, key2), (value1, value2) in files.items():
                if key2 == c:
                    control_info += list(zip([key2] * len(value2), list(range(len(value2) + 1))[1:], value2))
                    treatment_info += list(zip([key1] * len(value1), list(range(len(value1) + 1))[1:], value1))
            sample_info = control_info + treatment_info
            sample_info_df = pd.DataFrame(sample_info, columns=['group', 'replicate', 'fastq_1']).drop_duplicates()
            sample_info_df['fastq_2'] = ""
            sample_info_df['strandedness'] = "unstranded"
            sample_info_df['fastq_1'] = sample_info_df['fastq_1'].apply(self.add_path_elements, args=(fq_path, file_ext))
            # TODO: check that all data files exist?
            suffix = "" if all_unique else "_%d" % (i + 1)
            out_file = os.path.join(out_path, s + "_sample_info" + suffix + ".csv")
            # TODO: check if existing file would be overwritten?
            sample_info_df.to_csv(out_file, index=False)
            print("Output file written:", out_file)

    def export_sample_information_quantms(self, out_path, data_path=".", file_ext=".raw"):
        """Export sample information to CSV file (for nf-core/quantms Nextflow workflow)"""
        # TODO: support exclusion of samples
        # two-table experimental design format used by OpenMS:
        with open(out_path, "w") as output:
            # first table:
            header = ["Fraction_Group", "Fraction", "Spectra_Filepath", "Label", "Sample"]
            output.write("\t".join(header) + "\n")
            sample_counter = 1
            for cond_data in self._data["conditions"].values():
                for sample_data in cond_data["samples"].values():
                    for rep in sample_data["replicates"]:
                        path = self.add_path_elements(rep, data_path, file_ext)
                        # TODO: support fractions, labelling?
                        line = [str(sample_counter), "1", path, "1", str(sample_counter)]
                        output.write("\t".join(line) + "\n")
                        sample_counter += 1
            output.write("\n")
            # second table:
            header = ["Sample", "MSstats_Condition", "MSstats_BioReplicate"]
            output.write("\t".join(header) + "\n")
            sample_counter = 1
            for cond_name, cond_data in self._data["conditions"].items():
                biorep_counter = 1
                for sample_data in cond_data["samples"].values():
                    for rep in sample_data["replicates"]:
                        line = [str(sample_counter), cond_name, str(biorep_counter)]
                        output.write("\t".join(line) + "\n")
                        sample_counter += 1
                    biorep_counter += 1
        print("Output file written:", out_path)

    def export_json(self, out_path):
        """Export all data in JSON format"""
        with open(out_path, "w") as output:
            json.dump(self._data, output, default=str) # "default=str" required for "datetime" objects
        print("Output file written:", out_path)


def test():
    meta = OmicsMetadata("examples/Lexogen_May20.yaml")
    files = meta.get_comparison_files()
    assert len(files) == 20

    meta = OmicsMetadata("examples/TUT4-7_CRISPR.yaml")
    files = meta.get_comparison_files()
    assert len(files) == 7

    meta = OmicsMetadata("examples/Nanopore_lung.yaml")
    files = meta.get_comparison_files()
    assert len(files) == 3

    # proteomics examples (with biological and technical replicates):
    meta = OmicsMetadata("examples/20221021b_JR_LV_redacted_Colon_2022-10-18.yaml")
    files = meta.get_comparison_files()
    assert len(files) == 7

    # normalization of cell line names:
    assert OmicsMetadata.norm_cell_line("CaOv-3") == "CAOV3"
    print("Success.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Validate and convert YAML files containing metadata of omics experiments")
    parser.add_argument("yaml", help="YAML input file")
    parser.add_argument("data_dir", help="Directory containing data files (CSV export only)", nargs="?")
    parser.add_argument("out_dir", help="Output directory for CSV files (will be created if necessary)", nargs="?")
    parser.add_argument("-p", "--paired", help="RNA-seq was done using paired-end reads", action="store_true")
    parser.add_argument("-x", "--ext", help="File extension of data files (CSV export only)", default="")
    parser.add_argument("-j", "--json", help="Output filename for JSON export")
    args = parser.parse_args()
    if bool(args.data_dir) ^ bool(args.out_dir):
        parser.error("parameters 'data_dir' and 'out_dir' must be used together")
    meta = OmicsMetadata(args.yaml) # load and validate
    if args.data_dir and args.out_dir: # export CSV files?
        if args.ext and args.ext[0] != ".": # include leading dot in file extension
            args.ext = "." + args.ext
        meta.export_sample_information_deseq2(args.out_dir, args.data_dir, args.ext)
        meta.export_sample_information_rnaseq(os.path.join(args.out_dir, "sample_info.csv"),
                                              args.data_dir, args.ext, args.paired)
    if args.json:
        meta.export_json(args.json)
