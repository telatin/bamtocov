# Standard library
import std/[os, strutils, tables, sequtils, cpuinfo, algorithm]

# External dependencies
import docopt, hts

# Local modules
import ./covutils

const NimblePkgVersion {.strdefine.} = "prerelease"

# Named constants for clarity
const
  DEFAULT_EXCLUDE_FLAGS = 1796 # Unmapped(4) + Secondary(256) + QC-fail(512) + Duplicate(1024) = 1796
  READS_PER_MILLION = 1_000_000
  BASES_PER_KILOBASE = 1000

let
  version = NimblePkgVersion

type
  EKeyboardInterrupt = object of CatchableError

  # Basic type definitions for internal use
  stranded_counts_t = tuple[fwd, rev: int]
  feature_coords_t  = tuple[chrom, starts, stops, name: string, length: int]
  
  ProcessingOptions = object
    ## Command-line options affecting BAM processing
    mapq: uint8
    eflag: uint16
    threads: int
    fasta: string
    strict: bool        # Require full containment within feature
    paired: bool        # Count fragments (pairs) instead of individual reads - skip R2
    properPairs: bool   # Require reads from paired experiments to be properly paired
    stranded: bool      # Track forward/reverse strand counts separately
    do_rpkm: bool       # Calculate RPKM
    do_tpm: bool        # Calculate TPM (Transcripts Per Million)
    do_norm: bool       # Calculate counts/length
    do_coords: bool     # Output feature coordinates
    debug: bool
    verbose: bool

  WorkerOpts = object
    mapq: uint8
    eflag: uint16
    strict: bool
    paired: bool
    properPairs: bool
    threads: int
    fasta: string
    targetPath: string
    isGff: bool
    gffField: string
    gffSeparator: string
    gffIdentifier: string

  SampleResult = object
    counts: seq[tuple[name: string, c: stranded_counts_t]]
    targetCoords: seq[feature_coords_t]
    mappedTotal: float
    
  WorkerTask = object
    bamPath: string
    sampleIndex: int
    opts: WorkerOpts
    result: ptr SampleResult

proc handler() {.noconv.} =
  raise newException(EKeyboardInterrupt, "Keyboard Interrupt")

setControlCHook(handler)

# GFF parsing parameters (could be moved to a config object if needed)
var
  gffIdentifier = "ID"
  gffSeparator  = ";"
  gffField      = "CDS"

# Helper procedures for stranded counts
proc inc(c: var stranded_counts_t, reverse=false) =
  if reverse == false:
    c.fwd += 1
  else:
    c.rev += 1

proc counts(c: stranded_counts_t): int =
  c.fwd + c.rev

proc countsToString(c: stranded_counts_t, stranded: bool): string =
  if stranded:
    $(c.fwd) & "\t" & $(c.rev)
  else:
    $(c.fwd + c.rev)

proc add(s: var feature_coords_t, z: feature_coords_t) =
  # feature_coords_t = tuple[chrom, starts, stops, name: string, length: int]
  s.chrom &= ";" & z.chrom
  s.starts &= ";" & z.starts
  s.stops &= ";" & z.stops
  s.length += z.length

proc rpkm(f: feature_coords_t, alignmentsPerMillion: float, c: stranded_counts_t): float =
  # RPKM = (reads × 1,000,000 × 1,000) / (total_mapped_reads × feature_length)
  let kb: float = f.length.float / BASES_PER_KILOBASE.float
  if alignmentsPerMillion == 0:
    return 0.0
  float(counts(c)) / alignmentsPerMillion / kb

proc rpk(f: feature_coords_t, c: stranded_counts_t): float =
  # RPK = Reads Per Kilobase (unnormalized, used for TPM calculation)
  let kb: float = f.length.float / BASES_PER_KILOBASE.float
  if kb == 0:
    return 0.0
  float(counts(c)) / kb

proc tpm(rpk: float, totalRpk: float): float =
  # TPM = (RPK / sum_of_all_RPK) × 1,000,000
  # This ensures all TPM values sum to 1 million
  if totalRpk == 0:
    return 0.0
  (rpk / totalRpk) * READS_PER_MILLION.float

proc processOneFile(task: WorkerTask) {.thread, gcsafe.} =
  var bam: Bam
  var fasta: cstring = nil
  if task.opts.fasta.len > 0:
    fasta = cstring(task.opts.fasta)

  # Determine if we should try to load index (not possible for stdin or special files)
  let useIndex = task.bamPath != "-" and task.bamPath != "/dev/stdin" and
                 not task.bamPath.startsWith("/dev/fd/")

  # Open BAM with index support if applicable (enables optimizations when index available)
  if not open(bam, cstring(task.bamPath), threads=task.opts.threads, index=useIndex, fai=fasta):
    stderr.writeLine("Unable to open BAM file: ", task.bamPath)
    return

  # Load target table locally in the thread
  var targetTable: TableRef[string, seq[region_t]]
  if task.opts.isGff:
    try:
      targetTable = gff_to_table(task.opts.targetPath, task.opts.gffField, task.opts.gffSeparator, task.opts.gffIdentifier)
    except Exception as e:
      stderr.writeLine("ERROR: Unable to parse GFF file in worker: ", task.opts.targetPath, ": ", e.msg)
      return
  else:
    try:
      targetTable = bed_to_table(task.opts.targetPath)
    except Exception as e:
      stderr.writeLine("ERROR: Unable to parse BED file in worker: ", task.opts.targetPath, ": ", e.msg)
      return

  let cookedTarget = cookTarget(targetTable, bam)
  
  # Local tables for processing
  var localCounts = initTable[string, stranded_counts_t]()
  var localCoords = initTable[string, feature_coords_t]()
  
  # Prepare targetCoords and initialize zero counts for all target features
  # This ensures all features are present in output even if they have zero coverage
  for index, chrName in bam.hdr.targets:
    if index in cookedTarget:
      for interval in cookedTarget[index]:
        let
          c: feature_coords_t = (chrom: chrName.name, starts: $interval.start, stops: $interval.stop, name: interval.label, length: int(interval.stop - interval.start))

        if interval.label notin localCoords:
          localCoords[interval.label] = c
          localCounts[interval.label] = (fwd: 0, rev: 0)
        else:
          # Feature appears on multiple chromosomes or has multiple intervals
          localCoords[interval.label].add(c)

  # === OPTIMIZED COUNTING ALGORITHM ===
  # Performance optimizations implemented:
  # 1. Per-chromosome querying: Only query chromosomes with target features (when index available)
  # 2. Zero-coverage detection: Skip chromosomes with no mapped reads (via BAM index)
  # 3. Simplified overlap detection: Standard interval overlap check
  # 4. Removed redundant table lookups: All features pre-initialized

  var total: float = 0

  # Choose iteration strategy based on index availability
  if bam.idx != nil:
    # OPTIMIZED PATH: Use index for per-chromosome querying
    for index, chrName in bam.hdr.targets:
      if index notin cookedTarget:
        continue

      # Optimization 1: Zero-coverage detection using BAM index
      # Skip chromosomes with no mapped reads before expensive iteration
      let indexMappedCount = stats(bam.idx, index).mapped
      if indexMappedCount == 0:
        continue

      # Optimization 2: Query only this chromosome (avoids full BAM scan)
      for read in bam.query(chrName.name):
        total += 1

        # Apply quality and flag filters
        if read.mapping_quality < task.opts.mapq or ( (read.flag and task.opts.eflag) != 0):
          continue

        # Paired-end fragment counting: skip R2 to avoid double-counting fragments
        if task.opts.paired and read.flag.read2:
          continue

        # Proper pairs filter: skip reads from paired experiments that aren't properly paired
        # Flag 0x1 (1) = read is paired, Flag 0x2 (2) = read is properly paired
        if task.opts.properPairs:
          if (read.flag and 1) != 0:  # Read is from paired experiment
            if (read.flag and 2) == 0:  # But NOT properly paired
              continue

        # Optimization 3: Cache read properties for inner loop
        let readStart = read.start
        let readStop = read.stop
        let isReverse = read.flag.reverse

        # Check overlap with all features on this chromosome
        for region in cookedTarget[read.tid]:
          # Standard interval overlap: [readStart, readStop) overlaps [region.start, region.stop)
          if readStop > region.start and readStart < region.stop:
            # Strict mode: require full containment within feature
            if task.opts.strict and (readStart < region.start or readStop > region.stop):
              continue
            # Optimization 4: Skip hasKey check - all features were pre-initialized
            localCounts[region.label].inc(isReverse)
  else:
    # FALLBACK PATH: Full BAM iteration (no index available)
    for read in bam:
      total += 1
      if read.tid notin cookedTarget:
        continue

      # Apply quality and flag filters
      if read.mapping_quality < task.opts.mapq or ( (read.flag and task.opts.eflag) != 0):
        continue

      # Paired-end fragment counting: skip R2 to avoid double-counting fragments
      if task.opts.paired and read.flag.read2:
        continue

      # Proper pairs filter: skip reads from paired experiments that aren't properly paired
      if task.opts.properPairs:
        if (read.flag and 1) != 0:  # Read is from paired experiment
          if (read.flag and 2) == 0:  # But NOT properly paired
            continue

      # Cache read properties
      let readStart = read.start
      let readStop = read.stop
      let isReverse = read.flag.reverse

      # Check overlap with all features on this chromosome
      for region in cookedTarget[read.tid]:
        if readStop > region.start and readStart < region.stop:
          if task.opts.strict and (readStart < region.start or readStop > region.stop):
            continue
          localCounts[region.label].inc(isReverse)
             
  task.result[].mappedTotal = total / READS_PER_MILLION.float
  
  # Convert to seqs for result
  task.result[].counts = newSeq[tuple[name: string, c: stranded_counts_t]]()
  task.result[].targetCoords = newSeq[feature_coords_t]()
  
  for name, count in localCounts:
    task.result[].counts.add((name: name, c: count))
    
  for name, coord in localCoords:
    task.result[].targetCoords.add(coord)

proc main(argv: var seq[string]): int =
  let env_fasta = getEnv("REF_PATH")
  let doc = format("""
  BamToCounts $version

  Usage: bamtocounts [options] <Target> <BAM-or-CRAM>...

Arguments:                                                                                                                                                 

  <Target>       the BED (or GFF) file containing regions in which to count reads
  <BAM-or-CRAM>  the alignment file for which to calculate depth

Options:

  -T, --threads <threads>      BAM decompression threads [default: 0]
  -W, --workers <workers>      Number of parallel file processors [default: auto]
  -r, --fasta <fasta>          FASTA file for use with CRAM files [default: $env_fasta]
  -F, --flag <FLAG>            Exclude reads with any of the bits in FLAG set [default: $default_flags]
  -Q, --mapq <mapq>            Mapping quality threshold [default: 1]
  --paired                     Count fragments (pairs) by counting R1 only, not individual reads
  --proper-pairs               Require reads from paired experiments to be properly paired
  --strict                     Read must be contained, not just overlap, with feature
  --stranded                   Print strand-specific counts
  --coords                     Also print coordinates of each feature

  -g, --gff                    Force GFF for input (otherwise autodetected by .gff extension)
  -t, --type <feat>            GFF feature type to parse [default: CDS]
  -i, --id <ID>                GFF identifier [default: ID]

  -n, --rpkm                   Add a RPKM column
  -m, --tpm                    Add a TPM (Transcripts Per Million) column
  -l, --norm-len               Add a counts/length column
  -p, --precision INT          Digits for floating point precision [default: 3]
  --header                     Print header
  --verbose                    Print verbose output
  --debug                      Enable diagnostics
  -h, --help                   Show help
  """ % ["version", version, "env_fasta", env_fasta, "default_flags", $DEFAULT_EXCLUDE_FLAGS])

  let
    args = docopt(doc, version=version, argv=argv)
    digitsPrecision = parseInt($args["--precision"])

  # Parse command-line arguments into structured options
  var opts = ProcessingOptions(
    mapq: uint8(parse_int($args["--mapq"])),
    eflag: uint16(parse_int($args["--flag"])),
    threads: parse_int($args["--threads"]),
    fasta: if $args["--fasta"] != "nil": $args["--fasta"] else: "",
    strict: bool(args["--strict"]),
    paired: bool(args["--paired"]),
    properPairs: bool(args["--proper-pairs"]),
    stranded: bool(args["--stranded"]),
    do_rpkm: bool(args["--rpkm"]),
    do_tpm: bool(args["--tpm"]),
    do_norm: bool(args["--norm-len"]),
    do_coords: bool(args["--coords"]),
    debug: bool(args["--debug"]),
    verbose: bool(args["--verbose"])
  )

  if opts.debug:
    stderr.writeLine("args:", args)

  # GFF parsing options
  var prokkaGff: bool = args["--gff"]
  gffIdentifier = $args["--id"]
  gffField = $args["--type"]

  if not fileExists($args["<Target>"]):
    echo "ERROR: Target file does not exist: ", $args["<Target>"]
    quit(1)

  if ($args["<Target>"]).contains("gff") or ($args["<Target>"]).contains(".gtf"):
    if opts.debug:
      stderr.writeLine("Setting GFF/GTF format for: ", $args["<Target>"])
    prokkaGff = true

  var targetTable: TableRef[string, seq[region_t]]

  if prokkaGff == true:
    try:
      targetTable = gff_to_table($args["<Target>"], gffField, gffSeparator, gffIdentifier)
    except Exception as e:
      stderr.writeLine("ERROR: Unable to parse GFF file: ", $args["<Target>"], ": ", e.msg)
      quit(1)
  else: 
    try:
      targetTable = bed_to_table($args["<Target>"])
    except Exception as e:
      stderr.writeLine("ERROR: Unable to parse BED file: ", $args["<Target>"], ": ", e.msg)
      quit(1)  

  if opts.debug:
    stderr.writeLine("[OK] Target table loaded")

  if len(targetTable) == 0:
    stderr.writeLine("ERROR: No target regions found")
    quit(1)

  # Determine workers
  let numBamFiles = len(@(args["<BAM-or-CRAM>"]))
  var numWorkers: int
  if $args["--workers"] == "nil" or $args["--workers"] == "auto":
    numWorkers = min(numBamFiles, countProcessors())
  else:
    numWorkers = parse_int($args["--workers"])
    if numWorkers < 1: numWorkers = 1

  # Prepare worker options
  let workerOpts = WorkerOpts(
    mapq: opts.mapq,
    eflag: opts.eflag,
    strict: opts.strict,
    paired: opts.paired,
    properPairs: opts.properPairs,
    threads: opts.threads,
    fasta: opts.fasta,
    targetPath: $args["<Target>"],
    isGff: prokkaGff,
    gffField: gffField,
    gffSeparator: gffSeparator,
    gffIdentifier: gffIdentifier
  )

  var results = newSeq[SampleResult](numBamFiles)
  var workerThreads = newSeq[Thread[WorkerTask]](numBamFiles)
  var tasks = newSeq[WorkerTask](numBamFiles)
  
  let bamFiles = @(args["<BAM-or-CRAM>"])

  if opts.debug:
    stderr.writeLine("Processing ", numBamFiles, " files with ", numWorkers, " workers")

  # Start threads
  for i, bamFile in bamFiles:
    tasks[i] = WorkerTask(
      bamPath: bamFile,
      sampleIndex: i,
      opts: workerOpts,
      result: addr results[i]
    )
    createThread(workerThreads[i], processOneFile, tasks[i])

  # Wait for threads
  for i in 0 ..< numBamFiles:
    joinThread(workerThreads[i])
  
  # Aggregate and Output
  # We need a unified list of features. We can use the keys from the first result
  # (assuming all BAMs cover the same features, which they should given the same targetTable)
  # Or better, we should collect all keys from targetTable to be sure.
  
  # Collect all feature names from targetTable
  var allFeatures = newSeq[string]()
  # To preserve some order, we can iterate targetTable keys (chroms) sorted, then regions
  var sortedChroms = toSeq(targetTable.keys)
  sortedChroms.sort()
  
  for chrom in sortedChroms:
    for region in targetTable[chrom]:
       # We need the label that cookTarget produces.
       # cookTarget uses: if i.name == "": ($i.chrom & ":" & $i.start & "-" & $i.stop) else: i.name
       let name = if region.name == "": (region.chrom & ":" & $region.start & "-" & $region.stop) else: region.name
       allFeatures.add(name)
       
  # Header
  if args["--header"]:
    let coords = if opts.do_coords: "Chrom\tStart\tEnd\t" else: ""
    var header = "#Feature\t" & coords

    for i, bamFile in bamFiles:
      let sampleName = extractFilename(bamFile)
      if opts.stranded:
        header &= sampleName & "_Fwd\t" & sampleName & "_Rev\t"
      else:
        header &= sampleName & "_Counts\t"

      if opts.do_rpkm: header &= sampleName & "_RPKM\t"
      if opts.do_tpm: header &= sampleName & "_TPM\t"
      if opts.do_norm: header &= sampleName & "_NormLen\t"

    echo header.strip(chars={'\t'})

  # Pre-process results into Tables for fast lookup
  var resultCounts = newSeq[Table[string, stranded_counts_t]](numBamFiles)
  var resultCoords = newSeq[Table[string, feature_coords_t]](numBamFiles)

  for i in 0 ..< numBamFiles:
    resultCounts[i] = initTable[string, stranded_counts_t]()
    resultCoords[i] = initTable[string, feature_coords_t]()

    for item in results[i].counts:
      resultCounts[i][item.name] = item.c

    for item in results[i].targetCoords:
      resultCoords[i][item.name] = item

  # Calculate TPM if requested
  # TPM requires: 1) Calculate RPK for all features, 2) Sum RPK per sample, 3) Normalize
  var resultTpm = newSeq[Table[string, float]](numBamFiles)
  if opts.do_tpm:
    for i in 0 ..< numBamFiles:
      resultTpm[i] = initTable[string, float]()

      # First pass: calculate RPK for all features and sum
      # Note: allFeatures may contain duplicate names, so use a seen set
      var totalRpk: float = 0.0
      var seenFeatures = initTable[string, bool]()

      for feature in allFeatures:
        if not seenFeatures.hasKey(feature):
          seenFeatures[feature] = true
          if resultCounts[i].hasKey(feature) and resultCoords[i].hasKey(feature):
            let rpkValue = rpk(resultCoords[i][feature], resultCounts[i][feature])
            resultTpm[i][feature] = rpkValue  # Store RPK temporarily
            totalRpk += rpkValue

      # Second pass: normalize RPK to TPM (iterate over unique features only)
      if opts.debug:
        stderr.writeLine("Sample ", i, " totalRpk: ", totalRpk)

      for feature in seenFeatures.keys:
        if resultTpm[i].hasKey(feature):
          let tpmValue = tpm(resultTpm[i][feature], totalRpk)
          if opts.debug:
            stderr.writeLine("  Feature: ", feature, " RPK: ", resultTpm[i][feature], " TPM: ", tpmValue)
          resultTpm[i][feature] = tpmValue

  # Output rows
  for feature in allFeatures:
    var line = feature
    
    # Coordinates (from first sample that has them, or empty if none found)
    # We need to find a sample that has this feature to get coords
    var coordsStr = ""
    if opts.do_coords:
      var found = false
      for i in 0 ..< numBamFiles:
        # We need to look up in resultCoords[i] using feature name.
        # But resultCoords[i] values are feature_coords_t.
        # We need to ensure we keyed it by feature name.
        # In processOneFile: localCoords[interval.label] = c. c.name is interval.label.
        # So yes, c.name is the key.
        
        # However, iterating results[i].targetCoords gives us values.
        # We need to put them in table by name.
        # Let's fix the loop above.
        discard
        
      # Now look up
      for i in 0 ..< numBamFiles:
        if resultCoords[i].hasKey(feature):
          let c = resultCoords[i][feature]
          coordsStr = "\t" & c.chrom & "\t" & c.starts & "\t" & c.stops
          found = true
          break
      if not found:
        coordsStr = "\t.\t.\t."
      line &= coordsStr

    for i in 0 ..< numBamFiles:
      if resultCounts[i].hasKey(feature):
        let rawcounts = resultCounts[i][feature]
        # We need coords for RPKM/Norm
        # We can try to get it from resultCoords[i]
        var c: feature_coords_t
        if resultCoords[i].hasKey(feature):
            c = resultCoords[i][feature]
        
        if opts.stranded:
           line &= "\t" & $(rawcounts.fwd) & "\t" & $(rawcounts.rev)
        else:
           line &= "\t" & $(counts(rawcounts))

        if opts.do_rpkm:
           line &= "\t" & rpkm(c, results[i].mappedTotal, rawcounts).formatBiggestFloat(ffDecimal, digitsPrecision)
        if opts.do_tpm:
           if resultTpm[i].hasKey(feature):
             line &= "\t" & resultTpm[i][feature].formatBiggestFloat(ffDecimal, digitsPrecision)
           else:
             line &= "\t0.0"
        if opts.do_norm:
           if c.length > 0:
             line &= "\t" & ( counts(rawcounts) / c.length ).formatBiggestFloat(ffDecimal, digitsPrecision)
           else:
             line &= "\t0.0"
      else:
        # Feature not found in this BAM (e.g. chromosome missing)
        if opts.stranded: line &= "\t0\t0"
        else: line &= "\t0"
        if opts.do_rpkm: line &= "\t0.0"
        if opts.do_tpm: line &= "\t0.0"
        if opts.do_norm: line &= "\t0.0"
        
    echo line

when isMainModule:
  var args = commandLineParams()
  try:
    discard main(args)
  except EKeyboardInterrupt:
    stderr.writeLine( "Quitting.")
  except:
    stderr.writeLine( getCurrentExceptionMsg() )
    quit(1)