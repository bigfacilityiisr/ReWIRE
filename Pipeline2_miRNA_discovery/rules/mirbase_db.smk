PROJECT = config["project_dir"]

rule make_mirbase_db:
    input:
        fasta=config["mirbase"]
    output:
        nsq=f"{PROJECT}/reference/miRBase_db.nsq",
        nin=f"{PROJECT}/reference/miRBase_db.nin",
        nhr=f"{PROJECT}/reference/miRBase_db.nhr"
    shell:
        """
        mkdir -p {PROJECT:q}/reference
        makeblastdb \
            -in {input.fasta:q} \
            -dbtype nucl \
            -out {PROJECT:q}/reference/miRBase_db
        """
