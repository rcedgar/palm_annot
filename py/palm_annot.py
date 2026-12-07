#!/usr/bin/env python3

import sys
import argparse
import os
import random
import re
import shutil
import fasta

Usage = \
(
"Find RdRp in nt or aa sequences and trim non-RdRp "
" flanking sequence using '150pp150' trimming, i.e. allow no"
" more than 150aa before the palmprint start and no more than"
" 150aa after palmprint end, partial palmprints are allowed."
)

AP = argparse.ArgumentParser(description = Usage)

AP.add_argument("--input",
  required=True,
  help="Input FASTA")

AP.add_argument("--seqtype",
  required=True,
  choices=[ "nt", "aa" ],
  help="Sequence type (nt or aa)")

AP.add_argument("--fev",
  required=False,
  help="Annotation output file (tab-separated text in field=value format)")

AP.add_argument("--rdrp",
  required=False,
  help="Trimmed RdRp aa sequences (FASTA)")

AP.add_argument("--fullnt",
  required=False,
  help="Full-length nt input sequences where RdRp found (FASTA)")

AP.add_argument("--minscore",
  required=False,
  type=float,
  default=75,
  help="Minimum score for RdRp (0 to 100, default 75)")

AP.add_argument("--threads",
  type=int,
  required=False,
  help="Number of threads (default don't set thread options)")

AP.add_argument("--tmpdir",
  required=False,
  default="/tmp",
  help="Directory for temporary files (default /tmp)")

AP.add_argument("--keeptmp",
  required=False,
  default="no",
  choices=[ "no", "yes" ],
  help="Keep tmp files for trouble-shooting (default no)")

AP.add_argument("--white",
  required=False,
  choices=[ "truncate", "replace" ],
  default="truncate",
  help="Remove label white space by truncating or replacing (default truncate)")

AP.add_argument("--whitestr",
  required=False,
  default="_",
  help="Replacement string for --white replace (default '_')")

AP.add_argument("--dupes",
  required=False,
  choices=[ "delete", "relabel" ],
  default="delete",
  help="Eliminate duplicate labels by deleting sequence or relabeling (default delete)")

AP.add_argument("--pattern",
  required=False,
  default="/dupe@",
  help="Pattern to append to duplicate label, must contain @ which is replaced by 1,2... (default '/dupe@')")

AP.add_argument("--framestr",
  required=False,
  default="_frame=",
  help="Append this string to translated sequence labels followed by frame -3 .. +3 (default _frame=)")

AP.add_argument("--minpssmscore",
  required=False,
  type=float,
  default=10.0,
  help="Minimum PSSM score to report hit, 20 is high confidence (default 10.0)")

AP.add_argument("--catalytic",
  required=False,
  default="require",
  choices=[ "require", "report" ],
  help="Validate conserved catalytic residues (motif A Asp at offset 4,"
  " motif B Gly at offset 2, motif C Asp at offset 4) and motif order and"
  " spacing. require=reduce the RdRp score for each defect found, so that"
  " --minscore discards unreliable calls, report=annotate only, never"
  " change the score or discard a hit (default require)")

AP.add_argument("--maxmotifspan",
  required=False,
  type=int,
  default=400,
  help="Maximum residues from first to last motif start for --catalytic"
  " require, typical value is ~140 (default 400)")

Args = AP.parse_args()

if not Args.fullnt is None and Args.seqtype != "nt":
	sys.stderr.write("\n\nERROR --fullnt not supported for aa input\n\n")
	sys.exit(1)

# Parent directory of this script is git repo, needed to find HMMs etc.
RepoDir = os.path.dirname(os.path.realpath(__file__ + "/..")) + "/"
assert os.path.isdir(RepoDir)

TmpDir = Args.tmpdir
if not TmpDir.endswith("/"):
	TmpDir += "/"
if not os.path.isdir(TmpDir):
	sys.stderr.write("Not a directory: --tmpdir %s\n" % TmpDir)
	assert False

pid = os.getpid()
r = random.randint(0, 999999)
TmpPrefix = TmpDir + "palm_annot.%d.%d." % (pid, r)

fLog = None
if Args.keeptmp == "yes":
	LogFN = TmpPrefix + "exec.log"
	fLog = open(LogFN, "w")

def Exec(CmdLine):
	if not fLog is None:
		fLog.write("exec %s\n" % CmdLine)
	Code = os.system(CmdLine)
	if not fLog is None:
		fLog.write("code %d\n" % Code)
	if Code != 0:
		sys.stderr.write("\n")
		sys.stderr.write(CmdLine + "\n")
		sys.stderr.write("\n")
		sys.stderr.write("Error code %d\n" % Code)
		assert False

TmpFiles = []
def MakeTmp(Name):
	global TmpFiles, TmpPrefix
	FN = TmpPrefix + Name
	TmpFiles.append(FN)
	return FN

CleanFN = MakeTmp("clean")

CmdLine = RepoDir + "/py/fasta_clean.py"
CmdLine += " --input " + Args.input
CmdLine += " --output " + CleanFN
CmdLine += " --white " + Args.white
CmdLine += " --whitestr " + Args.whitestr
CmdLine += " --dupes " + Args.dupes
CmdLine += " --pattern " + Args.pattern
Exec(CmdLine)

if Args.seqtype == "nt":
	AaFN = MakeTmp("xlat")
	CmdLine = RepoDir + "bin/palmscan2"
	CmdLine += " -fasta_xlat " + CleanFN
	CmdLine += " -sep '%s'" % Args.framestr
	CmdLine += " -fastaout " + AaFN
	Exec(CmdLine)
	if Args.fullnt is None:
		Exec("rm -f " + CleanFN)
elif Args.seqtype == "aa":
	AaFN = CleanFN
else:
	assert False

PSSMModelFN = RepoDir + "pssms/palm.ppm"
PSSM_fev = MakeTmp("pssm.fev")
HMM_motif_fev = MakeTmp("hmm_motif.fev")
HMM_pm_fev = MakeTmp("hmm_pm.fev")
Dmnd_fev = MakeTmp("dmnd.fev")

CmdLine = RepoDir + "bin/palmscan2"
CmdLine += " -search_pssms " + AaFN
CmdLine += " -model " + PSSMModelFN
CmdLine += " -trunclabels"
CmdLine += " -min_palm_score %.1f" % Args.minpssmscore
CmdLine += " -fev " + PSSM_fev
if not Args.threads is None:
	CmdLine += "  -threads %d" % Args.threads
if Args.keeptmp == "yes":
	LogFN = MakeTmp("search_pssms.log")
	CmdLine += "  -log " + LogFN
Exec(CmdLine)

CmdLine = RepoDir + "py/palm_hmm_motif_search.py"
CmdLine += " --input " + AaFN
CmdLine += " --fev " + HMM_motif_fev
CmdLine += " --tmpdir " + TmpDir
if not Args.threads is None:
	CmdLine += "  --threads %d" % Args.threads
Exec(CmdLine)

CmdLine = RepoDir + "py/palm_hmm_search.py"
CmdLine += " --input " + AaFN
CmdLine += " --fev " + HMM_pm_fev
CmdLine += " --tmpdir " + TmpDir
if not Args.threads is None:
	CmdLine += "  --threads %d" % Args.threads
Exec(CmdLine)

CmdLine = RepoDir + "py/palm_diamond_motif_search.py"
CmdLine += " --input " + AaFN
CmdLine += " --fev " + Dmnd_fev
CmdLine += " --tmpdir " + TmpDir
if not Args.threads is None:
	CmdLine += "  --threads %d" % Args.threads
Exec(CmdLine)

OutputLabels = set()
LabelToFields = {}
for FN in [ PSSM_fev, HMM_motif_fev, HMM_pm_fev, Dmnd_fev ]:
	Labels1 = set()
	for Line in open(FN):
		Fields = Line[:-1].split('\t')

		Label = Fields[0]
		if not Label in OutputLabels:
			LabelToFields[Label] = []
			OutputLabels.add(Label)
		for Field in Fields[1:]:
			LabelToFields[Label].append(Field)

Tmp_fev = MakeTmp("merged.fev")
fTmpFev = open(Tmp_fev, "w")
LabelToL = {}
OutCount = 0
SeqCount = 0
def OnSeq(Label, Seq):
	global fTmpFev
	global OutCount
	global SeqCount
	SeqCount += 1

	if Label in OutputLabels:
		L = len(Seq)
		Line = Label
		for Field in LabelToFields[Label]:
			Line += "\t" + Field
		Line += "\taaseq=" + Seq
		fTmpFev.write(Line + "\n")
		OutCount += 1

sys.stderr.write("Merging...")
fasta.ReadSeqsOnSeq(AaFN, OnSeq, True)
fTmpFev.close()
sys.stderr.write(" done.\n")

Merged_fev = MakeTmp("pamerge.fev")
Merged_fa = None
if not Args.rdrp is None:
	Merged_fa = MakeTmp("pamerge.fa")

CmdLine = RepoDir + "bin/palmscan2"
CmdLine += " -pamerge " + Tmp_fev
CmdLine += " -minscore %.4g" % Args.minscore
CmdLine += " -fev " + Merged_fev
if not Merged_fa is None:
	CmdLine += " -fasta " + Merged_fa
# Scores are adjusted by validation below, so the score distribution
#   reported by pamerge would be misleading. Fatal errors are still shown.
CmdLine += " -quiet"
if Args.keeptmp == "no":
	LogFN = MakeTmp("pamerge.log")
	CmdLine += " -log " + LogFN
Exec(CmdLine)

################################################################
# Catalytic residue validation.
#
# The three palmprint motifs have perfectly conserved catalytic
# residues: Asp in motif A, Gly in motif B and the first Asp of the
# GDD in motif C. Motifs are reported with fixed lengths (A=12, B=14,
# C=8), so the catalytic residue is at a fixed offset in each motif,
# as can be verified in the consensus annotations of motif_stos/*.sto.
# A missing residue means the sequence is not a functional RdRp.
#
# The reported motif window is however sometimes off-register by a few
# positions, in which case the residue is present in the motif but not
# at the expected offset. That is a weaker defect than a residue which
# is absent altogether, so the two are penalized differently. A motif C
# whose GDD is shifted by one position is re-registered, which removes
# the defect. A motif which was not reported at all is also a weaker
# defect: it is not evidence against the remaining motifs, but it does
# mean the call rests on less evidence.
#
# Defects reduce the RdRp score rather than discarding the record, so
# that --minscore alone decides what is reported.
#
# Motif name, 1-based offset into motif, catalytic residue.
CATALYTIC = [ ("A", 4, "D"), ("B", 2, "G"), ("C", 4, "D") ]

MOTIF_LENGTHS = { "A" : 12, "B" : 14, "C" : 8 }

# Order of motifs along the sequence. Most RdRps are ABC, permuted
# palmprints (e.g. Birnaviridae) are CAB.
MOTIF_ORDERS = [ "ABC", "CAB" ]

# Subtracted from the RdRp score reported by pamerge. A single defect
#   leaves the score above the default --minscore, so the hit is still
#   reported, with a score which says the call is not high confidence.
#   Two or more defects fall below and are discarded.
PENALTY_ABSENT = 20	# catalytic residue not in the motif at all
PENALTY_SHIFT = 10	# in the motif, but not at the expected offset
PENALTY_MISSING = 10	# motif not reported

# How far the catalytic residue may be from its expected offset and
#   still be explained by an off-register motif window. Motif A has a
#   second conserved Asp, the gating residue, five positions after the
#   catalytic Asp; without this limit a sequence which has lost the
#   catalytic Asp is rescued by its gating Asp and scored as a shift.
MAX_SHIFT = 2

def GetFevValues(Line):
	Fields = Line.rstrip("\n").split("\t")
	Values = {}
	for Field in Fields[1:]:
		if "=" in Field:
			Name, Value = Field.split("=", 1)
			Values[Name] = Value
	return Fields, Values

# Observed residues at the catalytic offsets, '?' if motif not reported
def GetCatTriad(Values):
	Triad = ""
	for MotifName, Offset, Res in CATALYTIC:
		Seq = Values.get("seq" + MotifName)
		if Seq is None or len(Seq) < Offset:
			Triad += "?"
		else:
			Triad += Seq[Offset-1]
	return Triad

def GetMotifOrderSpan(Values):
	Poss = {}
	for MotifName, Offset, Res in CATALYTIC:
		Pos = Values.get("pos" + MotifName)
		if Pos is None:
			continue
		try:
			Poss[MotifName] = int(Pos)
		except ValueError:
			continue
	if len(Poss) < 2:
		return None, None
	Order = "".join(sorted(Poss.keys(), key = lambda Name: Poss[Name]))
	Span = max(Poss.values()) - min(Poss.values())
	return Order, Span

# True if Order is a subsequence of a valid motif order, so that
#   records with a missing motif are not rejected
def IsOrderOk(Order):
	for ValidOrder in MOTIF_ORDERS:
		i = 0
		for c in Order:
			i = ValidOrder.find(c, i)
			if i < 0:
				break
			i += 1
		else:
			return True
	return False

# Re-register motif C if its GDD is shifted by one position, i.e. is
#   at offsets 2-4 or 4-6 instead of 3-5. Updates seqC and posC and
#   returns the shift, 0 if no change was made.
def FixMotifC(Values):
	Seq = Values.get("seqC")
	Pos = Values.get("posC")
	AaSeq = Values.get("aaseq")
	if Seq is None or Pos is None or AaSeq is None:
		return 0
	if Seq[2:5] == "GDD":
		return 0
	L = MOTIF_LENGTHS["C"]
	for Shift in [ 1, -1 ]:
		if Seq[2+Shift:5+Shift] != "GDD":
			continue
		try:
			NewPos = int(Pos) + Shift
		except ValueError:
			return 0
		if NewPos < 1 or NewPos - 1 + L > len(AaSeq):
			continue
		Values["seqC"] = AaSeq[NewPos-1:NewPos-1+L]
		Values["posC"] = "%d" % NewPos
		return Shift
	return 0

# Penalty for one motif and a reason string, ("", 0) if no defect.
#   A catalytic residue which is absent from the motif is a much
#   stronger defect than one which is merely off-register.
def GetMotifPenalty(Values, MotifName, Offset, Res):
	Seq = Values.get("seq" + MotifName)
	if Seq is None or len(Seq) == 0:
		return PENALTY_MISSING, MotifName + ":missing"
	if len(Seq) >= Offset and Seq[Offset-1] == Res:
		return 0, ""
	Nearest = None
	for i in range(len(Seq)):
		if Seq[i] != Res:
			continue
		if abs(i+1 - Offset) > MAX_SHIFT:
			continue
		if Nearest is None or abs(i+1 - Offset) < abs(Nearest - Offset):
			Nearest = i+1
	if Nearest is None:
		return PENALTY_ABSENT, MotifName + ":absent"
	return PENALTY_SHIFT, "%s:shift%+d" % (MotifName, Nearest - Offset)

# RdRp score adjusted for validation defects, the defects found, and
#   the motif C shift applied, if any. Motif C is re-registered only
#   when the score is being adjusted, so that --catalytic report
#   leaves the pamerge annotation exactly as it was.
def GetAdjustedScore(Values, Adjust):
	try:
		Score = float(Values.get("rdrp", 0))
	except ValueError:
		Score = 0.0
	FixC = 0
	if Adjust:
		FixC = FixMotifC(Values)
	Reasons = []
	Penalty = 0
	for MotifName, Offset, Res in CATALYTIC:
		MotifPenalty, Reason = GetMotifPenalty(Values, MotifName, Offset, Res)
		Penalty += MotifPenalty
		if Reason != "":
			Reasons.append(Reason)

	# Motifs out of order or implausibly far apart means the motifs
	#   were merged from unrelated regions, not a weak palmprint.
	Order, Span = GetMotifOrderSpan(Values)
	Chimera = False
	if not Order is None:
		if not IsOrderOk(Order):
			Reasons.append("order")
			Chimera = True
		if Span > Args.maxmotifspan:
			Reasons.append("span")
			Chimera = True
	if Chimera:
		return 0.0, Reasons, FixC

	Score -= Penalty
	if Score < 0:
		Score = 0.0
	return Score, Reasons, FixC

ReportedLabels = set()
LabelToFixC = {}
LowScoreCount = 0
DiscardCount = 0
Scores = []
Adjust = (Args.catalytic == "require")
fMergedFev = None
if not Args.fev is None:
	fMergedFev = open(Args.fev, "w")

for Line in open(Merged_fev):
	Fields, Values = GetFevValues(Line)
	Label = Fields[0]
	RawScore = Values.get("rdrp")
	Score, Reasons, FixC = GetAdjustedScore(Values, Adjust)
	Scores.append(Score)
	if Adjust:
		if Score < Args.minscore:
			DiscardCount += 1
			continue
		if len(Reasons) > 0:
			LowScoreCount += 1

	# Labels of the records this run reports, i.e. scored >= --minscore
	#   and not discarded by validation. --fullnt is keyed on these, not
	#   on the candidates found by the searches.
	ReportedLabels.add(Label)
	if FixC != 0:
		LabelToFixC[Label] = (FixC, Values["seqC"])
	if fMergedFev is None:
		continue

	AnnotFields = [ "cat_triad=" + GetCatTriad(Values) ]
	AnnotFields.append("cat_ok=" + ("yes" if len(Reasons) == 0 else "no"))
	if len(Reasons) > 0:
		AnnotFields.append("cat_fail=" + ",".join(Reasons))
	if FixC != 0:
		AnnotFields.append("cat_fixC=%+d" % FixC)
	Order, Span = GetMotifOrderSpan(Values)
	if not Order is None:
		AnnotFields.append("motif_order=" + Order)
		AnnotFields.append("motif_span=%d" % Span)

	# aaseq is long, keep it last for readability
	OutFields = []
	for Field in Fields:
		Name = Field.split("=")[0]
		if Field.startswith("aaseq="):
			OutFields += AnnotFields
			AnnotFields = []
		if Name == "seqC" or Name == "posC":
			# may have been re-registered by FixMotifC
			Field = Name + "=" + Values[Name]
		elif Name == "rdrp" and Adjust:
			OutFields.append("rdrp_pamerge=" + RawScore)
			Field = "rdrp=%.1f" % Score
		OutFields.append(Field)
	OutFields += AnnotFields
	fMergedFev.write("\t".join(OutFields) + "\n")

if not fMergedFev is None:
	fMergedFev.close()

# Apply a motif C re-registration to the A:/B:/C: annotations in a
#   trimmed RdRp label, so that the FASTA agrees with the fev. Offsets
#   are relative to the trimmed sequence, so the shift is the same.
#   Left alone if the shifted motif does not match the trimmed sequence.
def FixLabelMotifC(Label, Seq, Shift, SeqC):
	Match = re.search(r"\bC:(\d+):(\S+)", Label)
	if Match is None:
		return Label
	Pos = int(Match.group(1))
	if Pos == 0:
		return Label
	NewPos = Pos + Shift
	if NewPos < 1 or Seq[NewPos-1:NewPos-1+len(SeqC)] != SeqC:
		return Label
	return Label[:Match.start()] + "C:%d:%s" % (NewPos, SeqC) + Label[Match.end():]

def OnRdrpSeq(Label, Seq):
	Name = Label.split()[0]
	if not Name in ReportedLabels:
		return
	if Name in LabelToFixC:
		Shift, SeqC = LabelToFixC[Name]
		Label = FixLabelMotifC(Label, Seq, Shift, SeqC)
	fasta.WriteSeq(fRdrp, Seq, Label)

if not Args.rdrp is None:
	if Adjust:
		fRdrp = open(Args.rdrp, "w")
		fasta.ReadSeqsOnSeq(Merged_fa, OnRdrpSeq)
		fRdrp.close()
	else:
		shutil.copyfile(Merged_fa, Args.rdrp)

def OnSeqFull(Label, Seq):
	if Label in NtLabels:
		fasta.WriteSeq(fFull, Seq, Label)

if not Args.fullnt is None:
	if Args.seqtype != "nt":
		sys.stderr
	fFull = open(Args.fullnt, "w")
	NtLabels = set()
	for Label in ReportedLabels:
		NtLabel = Label.split(Args.framestr)[0]
		NtLabels.add(NtLabel)
	fasta.ReadSeqsOnSeq(CleanFN, OnSeqFull)
	fFull.close()

if Args.keeptmp == "no":
	for FN in TmpFiles:
		Exec("rm -f " + FN)

OutCount = len(ReportedLabels)
Pct = 0
if SeqCount > 0:
	Pct = (100.0*OutCount)/SeqCount

# Score distribution. pamerge reports its own, but validation adjusts
#   scores after it runs, so pamerge is silenced and this is the truth.
Band100 = 0
Band90 = 0
BandMin = 0
BandLow = 0
for Score in Scores:
	if Score >= 100:
		Band100 += 1
	elif Score >= 90:
		Band90 += 1
	elif Score >= Args.minscore:
		BandMin += 1
	else:
		BandLow += 1

sys.stderr.write("\n%12u   Candidates merged\n" % len(Scores))
sys.stderr.write("%12u   RdRp score == 100 (high confidence)\n" % Band100)
sys.stderr.write("%12u   RdRp score >=  90\n" % Band90)
sys.stderr.write("%12u   RdRp score >=  %.4g\n" % (BandMin, Args.minscore))
sys.stderr.write("%12u   RdRp score <   %.4g (not reported)\n" \
  % (BandLow, Args.minscore))

sys.stderr.write("\n%u of %u (%.4g%%) palm sequences reported\n" % (OutCount, SeqCount, Pct))
if LowScoreCount > 0:
	sys.stderr.write("%u reported with reduced score, see cat_fail\n" % LowScoreCount)
sys.stderr.write("\n")
