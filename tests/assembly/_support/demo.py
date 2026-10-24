"""Deliberately synthetic, tiny examples; no research input is distributed."""

ASSEMBLY = """H\tVN:Z:1.0
S\tleft\tAACCGGTTAC
S\tbranchA\tACGATCGG
S\tbranchB\tACTTTCGG
S\tright\tGGCTAACCAA
S\tunplaced\tTTAACCGG
L\tleft\t+\tbranchA\t+\t2M
L\tleft\t+\tbranchB\t+\t2M
L\tbranchA\t+\tright\t+\t2M
L\tbranchB\t+\tright\t+\t2M
P\tcandidateA\tleft+,branchA+,right+\t2M,2M
P\tcandidateB\tleft+,branchB+,right+\t2M,2M
"""
ASSEMBLY_PEER = """H\tVN:Z:1.0
S\tprimary\tAACCGGTTACGATCGGCTAACCAA
S\talternate\tAACCGGTTACTTTCGGCTAACCAA
S\trepeat_copy\tTTACGATCGGAA
"""
PANGENOME = """H\tVN:Z:1.1
S\tflankL\tAACCGG
S\tcopy1\tATGACCTGA
S\tcopy2\tATGACCTGA
S\tflankR\tTTAACC
S\tnative_only\tCCCTTTAAGG
L\tflankL\t+\tcopy1\t+\t0M
L\tcopy1\t+\tflankR\t+\t0M
L\tflankL\t+\tcopy2\t+\t0M
L\tcopy2\t+\tflankR\t+\t0M
W\tDemoA\t1\tchrDemo\t0\t21\t>flankL>copy1>flankR
W\tDemoA\t2\tchrDemo\t0\t21\t>flankL>copy2>flankR
"""
PANGENOME_PEER = """H\tVN:Z:1.1
S\tflankL\tAACCGG
S\tcandidate1\tATGACCTGA
S\tcandidate2\tATGACCTGA
S\tinverted\tTCAGGTCAT
S\tflankR\tTTAACC
L\tflankL\t+\tcandidate1\t+\t0M
L\tcandidate1\t+\tflankR\t+\t0M
L\tflankL\t+\tcandidate2\t+\t0M
L\tcandidate2\t+\tflankR\t+\t0M
W\tDemoB\t1\tchrDemo\t0\t21\t>flankL>candidate1>flankR
"""


def load_demo(project, mode):
    from chromosort._assembly.core import DomainError
    if mode not in ("assembly", "pangenome"):
        raise DomainError("INVALID_ARGUMENT", "mode must be assembly or pangenome")
    sources = []
    texts = (ASSEMBLY, ASSEMBLY_PEER) if mode == "assembly" else (PANGENOME, PANGENOME_PEER)
    names = ("Synthetic branching unitigs", "Synthetic contig candidates") if mode == "assembly" else ("Synthetic perspective A", "Synthetic perspective B")
    for name, content in zip(names, texts):
        sources.append(project.call("import_gfa", {"name": name, "mode": mode, "text": content}))
    if mode == "pangenome":
        project.call("import_annotations", {"source_id": sources[0]["id"], "text":
            "##gff-version 3\ncopy1\tdemo\tgene\t1\t9\t.\t+\t.\tID=gene1;Name=Synthetic%20gene\n"
            "copy1\tdemo\tmRNA\t1\t9\t.\t+\t.\tID=transcript1;Parent=gene1\n"
            "copy1\tdemo\tCDS\t1\t9\t.\t+\t0\tID=cds1;Parent=transcript1\n"})
    return {"sources": sources, "limitations": ["Synthetic demonstration only; no biological inference."]}
