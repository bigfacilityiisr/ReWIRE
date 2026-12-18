PROJECT = config["project_dir"]

rule blast_mirna:
    input:
        query=f"{PROJECT}/mature_miRNAs.fa",
        db=f"{PROJECT}/reference/miRBase_db.nsq",
        nin=f"{PROJECT}/reference/miRBase_db.nin",
        nhr=f"{PROJECT}/reference/miRBase_db.nhr"
    output:
        f"{PROJECT}/mirna_vs_miRBase.txt"
    conda:
        "../envs/blast.yaml"
    shell:
        """
        blastn \
            -task blastn-short \
            -query {input.query:q} \
            -db {PROJECT:q}/reference/miRBase_db \
            -out {output:q} \
            -outfmt 6
        """
