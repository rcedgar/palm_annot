#!/usr/bin/env python3

import sys
import argparse
import os
import random
import fasta
import polhummer

Usage = \
(
"Search sequences for palmprint A,B and C motifs\n"
"using PH/PN HMMs (motif match states are annotated).\n"
)

if len(sys.argv) == 0:
	print(Usage)

# RepoDir = path name of repository
# Can be set in environment variable PALM_ANNOT_DIR, if not
#   set is assumed to be parent directory of this script.
RepoDir = os.environ.get("PALM_ANNOT_DIR", None)
if RepoDir is None:
	RepoDir = os.path.dirname(os.path.realpath(__file__ + "/.."))
if not RepoDir.endswith("/"):
	RepoDir += "/"

AP = argparse.ArgumentParser(description = Usage)

AP.add_argument("--input",
  required=True,
  help="Input FASTA")

AP.add_argument("--palmcore",
  required=False,
  help="FASTA output with RdRp/RT sequences trimmed to palmcore with motif annotations")

AP.add_argument("--fev",
  required=False,
  help="Results in field-equals-value (fev) format")

AP.add_argument("--tmpdir",
  required=False,
  default="/tmp",
  help="Directory for temporary files")

AP.add_argument("--evalue",
  required=False,
  default=1e-3,
  help="Max E-value for HMM search (default and recommended 1e-3)")

AP.add_argument("--dbsize",
  required=False,
  default=100000,
  help="Effective db size for E-value (-Z option of hmmsearch, default 100000)")

AP.add_argument("--threads",
  required=False,
  type=int,
  help="Number of hmmsearch threads (default --cpu option of hmmsearch not set)")

Args = AP.parse_args()
def Exec(CmdLine):
	Code = os.system(CmdLine)
	if Code != 0:
		sys.stderr.write("\n")
		sys.stderr.write(CmdLine + "\n")
		sys.stderr.write("\n")
		sys.stderr.write("Error code %d\n" % Code)
		assert False

TmpDir = Args.tmpdir
if not TmpDir.endswith("/"):
	TmpDir += "/"
if not os.path.isdir(TmpDir):
	sys.stderr.write("Not a directory: --tmpdir %s\n" % TmpDir)
	assert False

sys.stderr.write("Reading input...")
sys.stderr.flush()
SeqDict = fasta.ReadSeqsDict(Args.input, True)
SeqCount = len(SeqDict.keys())
sys.stderr.write(" %d seqs.\n" % SeqCount)

pid = os.getpid()
r = random.randint(0, 999999)
TmpPrefix = TmpDir + "palm_annot.mfhmm.%d.%d." % (pid, r)
sys.stderr.write("TmpPrefix = %s\n" % TmpPrefix)

fCore = None
fFev = None
if not Args.palmcore is None:
	fCore = open(Args.palmcore, "w")
if not Args.fev is None:
	fFev = open(Args.fev , "w")

DomTbl = TmpPrefix + "ph.domtbl"
HMMDb = RepoDir + "hmmdbs/motifs"

CmdLine = "hmmsearch"
CmdLine += " --domtbl " + DomTbl
if not Args.threads is None:
	CmdLine += " --cpu %d" % Args.threads
CmdLine += " -E %.3g" % Args.evalue
CmdLine += " -Z %d" % Args.dbsize
CmdLine += "  " + HMMDb
CmdLine += "  " + Args.input
CmdLine += " > /dev/null"

sys.stderr.write("Running hmmsearch...")
sys.stderr.flush()
Exec(CmdLine)
sys.stderr.write(" done.\n")

HMMs = set()
Labels = set()
LabelToHMM = {}
LabelToE = {}
sys.stderr.write("Parsing domtbl...")
sys.stderr.flush()
for Line in open(DomTbl):
	if Line.startswith('#'):
		continue
	Fields = Line[:-1].split()
	Label = Fields[0].split()[0]
	HMM = Fields[3].split('.')[0]
	E = float(Fields[11])
	if E > Args.evalue:
		continue
	HMMs.add(HMM)
	if Label not in Labels:
		Labels.add(Label)
		LabelToHMM[Label] = HMM
		LabelToE[Label] = E
	elif E < LabelToE[Label]:
		LabelToHMM[Label] = HMM
		LabelToE[Label] = E
sys.stderr.write("%d HMM hits\n" % (len(Labels)))

Exec("rm -f " + DomTbl)

HMMToLabels = {}
for HMM in HMMs:
	HMMToLabels[HMM] = []
for Label in Labels:
	HMM = LabelToHMM[Label]
	HMMToLabels[HMM].append(Label)

def FindMotif(Seq, Motif):
	if Seq is None or Motif is None or Motif == "" or Motif == "-" or Motif == ".":
		return 0

	n = Seq.find(Motif)
	r = Seq.rfind(Motif)
	if n != r:
		return -1
	return n

# hmmalign discards '*' (stop codon) characters, so motifs can only be
#   found in a '*'-stripped copy of the input sequence. StripSeq is that
#   copy and StripToInput maps its offsets back to the input sequence.
def StripStops(InputSeq):
	StripSeq = ""
	StripToInput = []
	for i in range(len(InputSeq)):
		c = InputSeq[i]
		if c == "*":
			continue
		StripToInput.append(i)
		StripSeq += c
	return StripSeq, StripToInput

# Offset in the stripped sequence to offset in the input sequence.
#   FindMotif sentinels (0 = not applicable, -1 = not found or ambiguous)
#   pass through unchanged.
def ToInputPos(StripToInput, Pos):
	if Pos <= 0:
		return Pos
	return StripToInput[Pos]

def GetTrimSeq(Seq, PosA, PosB, PosC):
	if PosA > 0 and PosC > 0:
		Lo = PosA - 149
		Hi = PosC + 150
	elif PosC > 0:
		Lo = PosC - 200
		Hi = PosC + 150
	elif PosB > 0:
		Lo = PosB - 150
		Hi = PosB + 150
	elif PosA > 0:
		Lo = PosA - 149
		Hi = PosA + 200
	else:
		return None
	if Lo < 0:
		Lo = 0
	L = len(Seq)
	if Hi > L:
		Hi = L
	return Seq[Lo:Hi]

def OnChunkSeq(Label, Seq):
	Label = Label.split()[0]
	SeqA, SeqB, SeqC = polhummer.GetMotifs(Seq)
	if SeqA == "" and SeqB == "" and SeqC == "":
		return
	# Motifs are located in a '*'-stripped copy of the input sequence,
	# because hmmalign discards '*' and therefore never reports a motif
	# containing one. Trimming also uses the stripped copy. Only the fev
	# positions are mapped back to input coordinates, which is what
	# callers need in order to locate a motif in their own sequence.
	InputSeq = SeqDict[Label].upper()
	FullSeq, StripToInput = StripStops(InputSeq)
	E = LabelToE[Label]
	FullPosA = FindMotif(FullSeq, SeqA)
	FullPosB = FindMotif(FullSeq, SeqB)
	FullPosC = FindMotif(FullSeq, SeqC)
	TrimSeq = GetTrimSeq(FullSeq, FullPosA, FullPosB, FullPosC)
	if TrimSeq is None:
		return

	USeqA = SeqA.replace("-", "")
	USeqB = SeqB.replace("-", "")
	USeqC = SeqC.replace("-", "")

	TrimPosA = FindMotif(TrimSeq, USeqA)
	TrimPosB = FindMotif(TrimSeq, USeqB)
	TrimPosC = FindMotif(TrimSeq, USeqC)

	ABCAnnot = "A:%d:%s" % (TrimPosA+1, SeqA)
	ABCAnnot += " B:%d:%s" % (TrimPosB+1, SeqB)
	ABCAnnot += " C:%d:%s" % (TrimPosC+1, SeqC)
	NewLabel = Label + " " + ABCAnnot + " " + "HMM:" + HMM
	if not fCore is None:
		fasta.WriteSeq(fCore, TrimSeq, NewLabel)

	FevRec = Label
	FevRec += "\tmotif_hmm=%s" % (HMM)
	FevRec += "\tmotif_hmm_evalue=%.3g" % (E)
	if FullPosA >= 0:
		FevRec += "\tmotif_hmm_seqA=%s" % (SeqA)
		FevRec += "\tmotif_hmm_posA=%d" % (ToInputPos(StripToInput, FullPosA)+1)
	if FullPosB >= 0:
		FevRec += "\tmotif_hmm_seqB=%s" % (SeqB)
		FevRec += "\tmotif_hmm_posB=%d" % (ToInputPos(StripToInput, FullPosB)+1)
	if FullPosC >= 0:
		FevRec += "\tmotif_hmm_seqC=%s" % (SeqC)
		FevRec += "\tmotif_hmm_posC=%d" % (ToInputPos(StripToInput, FullPosC)+1)
	if not fFev is None:
		fFev.write(FevRec + "\n")

for HMM in HMMs:
	sys.stderr.write(HMM + "\n")

	HMMFN = RepoDir + "motif_hmms/" + HMM + ".hmm"
	StoFN = RepoDir + "motif_stos/" + HMM + ".sto"
	if not os.path.isfile(HMMFN):
		sys.stderr.write("HMM not found %s\n" % HMMFN)
		assert False
	if not os.path.isfile(StoFN):
		sys.stderr.write("Stockholm file not found %s\n" % StoFN)
		assert False
	polhummer.ReadSto(StoFN)

	HitsFaFN = TmpPrefix + "hits.fa"
	HMMLabels = HMMToLabels[HMM]
	N = len(HMMLabels)
	M = 5000
	Lo = 0
	while True:
		if Lo >= N:
			break
		Hi = Lo + M
		if Hi > N:
			Hi = N
		f = open(HitsFaFN, "w")
		for i in range(Lo, Hi):
			Label = HMMLabels[i]
			Seq = SeqDict[Label]
			fasta.WriteSeq(f, Seq, Label)
		f.close()
		Lo = Hi

		ChunkA2mFN = TmpPrefix + "chunk.a2m"
		CmdLine = "hmmalign "
		CmdLine += " --outformat a2m"
		CmdLine += " " + HMMFN
		CmdLine += " " + HitsFaFN
		CmdLine += " > " + ChunkA2mFN
		Exec(CmdLine)

		fasta.ReadSeqsOnSeq(ChunkA2mFN, OnChunkSeq)

		Exec("rm -f " + ChunkA2mFN)
		Exec("rm -f " + HitsFaFN)

if not fCore is None:
	fCore.close()
if not fFev is None:
	fFev.close()
