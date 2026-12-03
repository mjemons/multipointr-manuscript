import numpy as np 
import re
import json
np.random.seed(1234)

container: "docker://continuumio/miniconda3:26.5.3"

rule all: 
    input: 
          sim = "outs/simulation_plot.pdf",
          keren = ["outs/keren_example_diagnostics.pdf", "outs/keren_example.pdf", "outs/keren_model.txt"],
          cords = ["outs/cords_example_diagnostics.pdf", "outs/cords_example.pdf", "outs/cords_model.txt"]

rule spaSim:
    output: powerRdsImmune = "outs/power_raw_immune.rds",
            plotRdsImmune = "outs/examples_immune.rds",
            powerRdsSosta = "outs/power_raw_sosta.rds",
            plotRdsSosta = "outs/examples_sosta.rds",
    conda: "envs/sim.yml"
    threads: 25
    resources: mem_mb = 250000
    script:
            "code/01-spaSim.R"

rule plotSpaSim:
    input: powerRdsImmune = "outs/power_raw_immune.rds",
           plotRdsImmune = "outs/examples_immune.rds",
           powerRdsSosta = "outs/power_raw_sosta.rds",
           plotRdsSosta = "outs/examples_sosta.rds"
    output: pdf = "outs/simulation_plot.pdf"
    conda: "envs/plotSim.yml"
    script:
            "code/02-plotSim.R"

rule KerenExample:
    output: pdfDiagnostic = "outs/keren_example_diagnostics.pdf",
            pdfResult = "outs/keren_example.pdf",
            mdlResult = "outs/keren_model.txt"
    conda: "envs/usecase.yml"
    script:
            "code/03-keren.R"

rule downloadCordsData:
    output:
        rds="data/Cords/SingleCellExperiment Objects/sce_all_annotated.rds"
    params:
        zipfile="data/raw/cords2024/SingleCellExperiment_Objects.zip"
    shell:
        """
        mkdir -p "$(dirname "{params.zipfile}")"
        wget -c 'https://zenodo.org/records/7961844/files/SingleCellExperiment%20Objects.zip?download=1' \
            -O "{params.zipfile}"
        mkdir -p "data/Cords"

        python -m zipfile -e \
            "{params.zipfile}" \
            "data/Cords"
        """

rule CordsExample:
     input: rds = "data/Cords/SingleCellExperiment Objects/sce_all_annotated.rds"
     output: pdfDiagnostic = "outs/cords_example_diagnostics.pdf",
             pdfResult = "outs/cords_example.pdf",
             mdlResult = "outs/cords_model.txt"
     conda: "envs/usecase.yml"
     script:
             "code/04-cords.R"