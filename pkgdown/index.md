```{=html}
<div class="ml-home">

<!-- =====================================================================
     HERO + INTERACTIVE PIPELINE ASTROLABE
     ===================================================================== -->
<section class="ml-card ml-hero-card ml-hero-unified" aria-label="MastroLab overview">
  <div class="ml-hero-grid">
    <div class="ml-hero-main">
      <div class="ml-hero-top">
        <span class="ml-ring-pill">
          <span class="ml-ring-pill-dot" aria-hidden="true"></span>
          Metabolomics &times; Astrolabe &middot; R Package
        </span>
        <h1 class="ml-hero-title">
          Navigate metabolomics by evidence.<br>
          Figures that hold up.
        </h1>
        <p class="ml-hero-lead">
          MastroLab helps you choose how to process your metabolomics data with
          evidence from the data themselves, tests which findings remain stable
          across candidate pipelines, and turns results into journal-sized
          figures, a Methods paragraph, and HTML reports.
        </p>
      </div>

      <div class="ml-hero-actions">
        <a class="ml-btn ml-btn-primary" href="articles/getting-started.html">
          <span>Run your first analysis</span>
          <svg class="ml-btn-arrow" width="16" height="16" viewBox="0 0 16 16" fill="none" aria-hidden="true">
            <path d="M3 8h10M9 4l4 4-4 4" stroke="currentColor" stroke-width="2.2" stroke-linecap="round" stroke-linejoin="round"/>
          </svg>
        </a>
        <a class="ml-btn ml-btn-secondary" href="articles/from-a-spreadsheet.html">
          Import your spreadsheet
        </a>
        <a class="ml-btn ml-btn-secondary" href="articles/pipelines-at-a-glance.html">
          Choose a workflow
        </a>
      </div>

      <div class="ml-install-bar">
        <div class="ml-install-code-wrap">
          <div class="ml-install-head">
            <div class="ml-install-tabs" role="group" aria-label="Choose installation source">
              <button type="button" class="ml-install-tab" data-install-mode="github" aria-pressed="true">
                GitHub (development version)
              </button>
              <button type="button" class="ml-install-tab" data-install-mode="bioc" aria-pressed="false">
                Bioconductor (after acceptance)
              </button>
            </div>
            <span id="ml-install-note" class="ml-install-note">Requires R &ge; 4.6.0</span>
          </div>
          <code id="ml-install-cmd" class="ml-install-code">install.packages("remotes"); remotes::install_github("moutazhelal/MastroLab")</code>
        </div>
        <span class="ml-copy-wrap">
          <button type="button" id="ml-copy-install" class="ml-copy-btn"
                  command="--copy" commandfor="ml-install-cmd">
            Copy
          </button>
          <span class="ml-copy-tip" role="status"></span>
        </span>
      </div>
      <p class="ml-install-os-note">
        Install the development version from GitHub, or use the Bioconductor tab after package acceptance. On macOS, SVG export and font embedding in PDF and EPS figures require <a href="https://www.xquartz.org/">XQuartz</a>; PNG and TIFF exports are unaffected.
      </p>
    </div>

    <!-- Seamless interactive assessRobustness() astrolabe -->
    <div class="ml-hero-visual" id="ml-astrolabe-widget">
      <script src="multiverse-data.js"></script>
      <div class="ml-dial-wrap">
        <svg id="ml-multiverse-svg" class="ml-dial-svg ml-multiverse-svg" viewBox="0 0 360 360"
             role="img"
             aria-label="Interactive astrolabe of assessRobustness() results on the simulated example data: click to pause or resume, or drag the outer ring across 12 preprocessing pipelines">
        </svg>
        <noscript>
          <p class="ml-noscript-note">
            Enable JavaScript to sweep interactively across all 12 preprocessing
            pipelines compared with <code>assessRobustness()</code> on <code>exampleData()</code>.
          </p>
        </noscript>
      </div>
      <button type="button" id="ml-pipe-pill" class="ml-pipe-pill"
              title="Click to pause or resume pipeline sweep; drag outer ring to scrub">
        <span class="ml-pipe-live-dot" aria-hidden="true"></span>
        <span id="ml-pipe-label">P01 &middot; None &rarr; PQN &rarr; log2 &rarr; halfMin</span>
      </button>
    </div>
  </div>

  <div class="ml-telemetry-strip" aria-label="Package highlights">
    <div class="ml-stat-pill">
      <span class="ml-ring-dot ml-dot-plum" aria-hidden="true"></span>
      <strong>39</strong><span>plot functions</span>
    </div>
    <div class="ml-stat-pill">
      <span class="ml-ring-dot ml-dot-teal" aria-hidden="true"></span>
      <strong>68</strong><span>registered methods</span>
    </div>
    <div class="ml-stat-pill">
      <span class="ml-ring-dot ml-dot-amber" aria-hidden="true"></span>
      <strong>26</strong><span>tutorials &amp; guides</span>
    </div>
  </div>
</section>

<!-- =====================================================================
     HOUSE FIGURE STYLES ("mastro" <-> "ring")
     ===================================================================== -->
<section class="ml-card ml-studio-card" aria-labelledby="ml-studio-heading">
  <div class="ml-studio-header">
    <div class="ml-studio-titles">
      <span class="ml-kicker-rule" aria-hidden="true"></span>
      <div class="ml-eyebrow-plum">House figure styles</div>
      <h2 id="ml-studio-heading" class="ml-section-title">
        Same data, two house styles
      </h2>
      <p class="ml-studio-sub">
        Every plot function shares one grammar (<code>?figureOptions</code>) and keeps <code>plotData()</code> identical across styles. Switch between <code>"mastro"</code> (default) and <code>"ring"</code> across figures drawn by MastroLab.
      </p>
      <a class="ml-studio-gallery-link" href="articles/plot-gallery.html">
        Browse all 39 plot functions <span aria-hidden="true">&rarr;</span>
      </a>
    </div>

    <div class="ml-style-toggle" role="group" aria-label="Choose MastroLab figure house style">
      <button type="button" class="ml-style-btn" data-fig-style="mastro" aria-pressed="true">
        style = "mastro"
      </button>
      <button type="button" class="ml-style-btn" data-fig-style="ring" aria-pressed="false">
        style = "ring"
      </button>
    </div>
  </div>

  <!-- Plot family tabs (accessible tablist) -->
  <div class="ml-family-tabs" role="tablist" aria-label="Showcase figure families">
    <button type="button" role="tab" id="ml-ftab-discovery" data-fig-family="discovery" aria-selected="true" tabindex="0">
      1. Discovery (PCA &amp; Volcano)
    </button>
    <button type="button" role="tab" id="ml-ftab-forms" data-fig-family="forms" aria-selected="false" tabindex="-1">
      2. Forms (Feature &amp; Scree)
    </button>
    <button type="button" role="tab" id="ml-ftab-robustness" data-fig-family="robustness" aria-selected="false" tabindex="-1">
      3. Robustness (Overlap &amp; Variance)
    </button>
  </div>

  <div class="ml-figure-stage" role="tabpanel" id="ml-figure-tabpanel" aria-labelledby="ml-ftab-discovery">
    <div class="ml-figure-plate">
      <img id="ml-studio-img"
           src="figures/showcase-discovery-mastro.png"
           width="1632" height="736"
           alt="MastroLab PCA scores and limma volcano plot rendered in the default mastro house style"
           fetchpriority="high" />
    </div>
    <div class="ml-figure-bar">
      <code id="ml-studio-code" class="ml-figure-code">patchwork::wrap_plots(plotScores(exPCA, samples = "study"), plotVolcano(ex))</code>
      <span id="ml-studio-note" class="ml-figure-note">Floating axes, plum rule kicker, solid black-edged points, and dashed fold-change lines.</span>
    </div>
    <p class="ml-note-inline">
      <code>ex</code> is the example data after the workflow shown below; <code>exPCA &lt;- fitPCA(ex)</code>; <code>exRob</code> is the <code>assessRobustness()</code> result of 6 pipelines (3 drift &times; 2 normalization methods).
    </p>
  </div>
</section>

<!-- =====================================================================
     PACKAGE CAPABILITIES
     ===================================================================== -->
<section class="ml-pillars-grid" aria-label="What MastroLab does">
  <article class="ml-card ml-pillar-card">
    <span class="ml-badge ml-badge-plum">01 &middot; Evidence</span>
    <h2 class="ml-pillar-title">Choose with evidence</h2>
    <p>
      <code>assessDrift()</code>, <code>assessNormalization()</code> (with a measured
      dilution factor such as osmolality), and <code>assessImputation()</code>
      (without detection-limit censoring) compare candidate methods without using
      group labels and name one when both halves of the resamples agree.
      <code>assessBatch()</code>, <code>assessTransformation()</code>,
      <code>assessScaling()</code>, and <code>assessNormalization()</code> without a
      measured factor show diagnostic numbers only. None of them modifies your
      data; you choose which method to apply.
    </p>
    <a class="ml-pillar-link" href="articles/choosing-methods-with-evidence.html">
      Choosing methods with evidence <span aria-hidden="true">&rarr;</span>
    </a>
  </article>

  <article class="ml-card ml-pillar-card">
    <span class="ml-badge ml-badge-teal">02 &middot; Robustness</span>
    <h2 class="ml-pillar-title">See which findings hold</h2>
    <p>
      <code>assessRobustness()</code> reruns your comparison under every valid
      combination of processing steps you list, decomposes statistic variance across
      preprocessing stages, and reports, feature by feature, in how many pipelines a
      finding remains significant.
    </p>
    <a class="ml-pillar-link" href="articles/statistics-that-hold-up.html">
      Statistics that hold up <span aria-hidden="true">&rarr;</span>
    </a>
  </article>

  <article class="ml-card ml-pillar-card">
    <span class="ml-badge ml-badge-amber">03 &middot; Publication</span>
    <h2 class="ml-pillar-title">Ready for the paper</h2>
    <p>
      One function per figure (<code>plotVolcano()</code>, <code>plotScores()</code>, &hellip;)
      at exact journal dimensions (<code>figureSpec()</code>, <code>saveFigure()</code>);
      <code>methodsText()</code> writes your Methods paragraph and references from the
      provenance log; <code>reportQC()</code>, <code>reportAssessment()</code>, and
      <code>reportResults()</code> assemble self-contained HTML reports.
    </p>
    <div class="ml-demo-reports" aria-label="Example HTML reports">
      <a class="ml-demo-chip" href="reports/qc-report.html" target="_blank" rel="noopener">QC report demo &#8599;</a>
      <a class="ml-demo-chip" href="reports/assessment-report.html" target="_blank" rel="noopener">Assessment demo &#8599;</a>
      <a class="ml-demo-chip" href="reports/results-report.html" target="_blank" rel="noopener">Results demo &#8599;</a>
    </div>
    <a class="ml-pillar-link" href="articles/figures-and-reporting.html">
      Figures and reporting <span aria-hidden="true">&rarr;</span>
    </a>
  </article>
</section>

<!-- =====================================================================
     FIRST ANALYSIS + GUIDED ROUTES
     ===================================================================== -->
<section class="ml-workflow-grid" aria-label="First analysis and guides">
  <div class="ml-card ml-code-card">
    <div class="ml-code-header">
      <div>
        <div class="ml-eyebrow-plum">A First Analysis</div>
        <h2 class="ml-card-title">32 LC-MS injections, end to end</h2>
      </div>
      <div class="ml-ledger-toggle" role="group" aria-label="Toggle between R workflow and generated Methods paragraph">
        <button type="button" class="ml-ledger-btn" data-ledger="code" aria-pressed="true">R Pipeline</button>
        <button type="button" class="ml-ledger-btn" data-ledger="methods" aria-pressed="false">methodsText(ex)</button>
      </div>
    </div>

    <div id="ml-ledger-code" class="ml-ledger-pane">
      <p class="ml-muted-copy">
        These lines compare drift corrections and apply the drift step first,
        inspect inter-batch numbers and align batches before judging and
        filtering features on the aligned values, normalize and transform
        measured intensities, test treated against control, and draw the
        volcano plot above.
      </p>
      <pre class="ml-code-block"><code class="language-r">library(MastroLab)
ex &lt;- exampleData()
ex &lt;- assessDrift(ex, candidates = c("none", "linear", "loess"), seed = 42L)
driftMethod &lt;- suggested(ex, "assessDrift")
if (is.na(driftMethod)) driftMethod &lt;- "loess"
ex &lt;- correctDrift(ex, method = driftMethod)
ex &lt;- assessBatch(ex, candidates = c("none", "batchRatio"), seed = 42L)
ex &lt;- correctBatch(ex, method = "batchRatio")
ex &lt;- qcMetrics(ex, from = "batchCorrected")
ex &lt;- filterFeatures(ex)
pipe &lt;- mastroPipeline(
    normalizeSamples = list(method = "pqn", reference = "pooledQC"),
    transformValues = "log"
)
ex &lt;- pretreat(ex, pipe)
ex &lt;- testContrast(ex, group = "group", contrast = c("treated", "control"))
plotVolcano(ex)
methodsText(ex)</code></pre>
      <p class="ml-note-inline">
        When sample quotients are strongly asymmetric on a cohort, <code>normalizeSamples()</code> raises a sampling-aware symmetry warning naming the affected non-blank samples; inspect it with <code>plotSymmetry()</code> and <code>assessRobustness()</code> rather than switching methods on the warning alone.
      </p>
    </div>

    <div id="ml-ledger-methods" class="ml-ledger-pane" hidden>
      <p class="ml-muted-copy">
        Output of <code>methodsText(ex)</code> from the provenance log of the workflow above (plus 11 full references in <code>$citations</code> and <code>$bibtex</code>):
      </p>
      <blockquote class="ml-methods-quote">
        <p>
          Metabolomics data (110 features across 32 injections: 4 dilutionQC, 10 pooledQC, 2 processBlank, 16 study) were processed and analyzed with MastroLab 0.99.0, as recorded in the provenance log; this text was generated with MastroLab 0.99.0 in R 4.6.2. Quality-control metrics were computed (<code>qcMetrics()</code>; metric definitions: doi:10.1007/s11306-018-1367-3; doi:10.1007/s11306-022-01926-3) with the flagging thresholds maxRSD = 30, maxDRatio = 50, minQCDetection = 0.7, minStudyDetection = 0.8, maxBlankRatio = 0.2, minDilutionCor = 0.7, minSampleDetection = 0.5, outlierAlpha = 0.001, maxISDeviation = 3.5; 20 feature(s) and 0 sample(s) were flagged. <code>filterFeatures()</code> (useQCFlags = TRUE) excluded 20 feature(s) without deleting them, leaving 90 active. In the object as analyzed, 90/110 features and 32/32 samples are active.
        </p>
        <p>
          Candidate methods for drift were compared on layer "raw" without modifying assay layers (result "assessDrift"; primary criterion: heldOutMedianRSD, within-batch pooled held-out QC RSD); they were ranked using 10000 resample(s) and a 10% improvement margin (doi:10.1038/s41598-021-82017-6); the two halves of the resamples (5000 each) named the same method; suggested: "none". Held-out QC RSD was computed within-batch (<code>trainingQCRSD</code> remains run-wide across all batches); differences between batches (batch offsets) are not judged by this check and require <code>assessBatch()</code> or the <code>batch</code> stage of <code>assessPipelines()</code>. Candidate methods for batch were compared on layer "driftCorrected" without modifying assay layers (result "assessBatch"; primary criterion: heldOutRmsRSD); the check shows its numbers without naming a method, and the method applied, if any, was the analyst's choice.
        </p>
        <p>
          Layer "transformed" (used by <code>testContrast()</code>; pipeline SHA-256: 597659a99de5) was produced from "raw" by, in order: concurrent QC / reference-material batch ratio scaling (batch = "batchRatio", same method applied to internal standards; doi:10.1186/s13059-023-03047-z) -&gt; probabilistic quotient normalization (normalization = "pqn", reference = "pooledQC", same per-sample factors applied to internal standards; doi:10.1021/ac051632c) -&gt; logarithm (transformation = "log", base = 2, same method applied to internal standards; doi:10.1038/srep38881).
        </p>
        <p>
          Statistical and multivariate analyses: <code>testContrast()</code> via limma on layer "transformed" (treated vs control; group = "group", samples = "study", trend = TRUE, robust = TRUE, adjustScope = "perContrast"; BH-adjusted p &lt; 0.05).
        </p>
      </blockquote>
    </div>
  </div>

  <!-- Guided routes -->
  <div class="ml-card ml-routes-card">
    <div class="ml-eyebrow-teal">Where Next</div>
    <h2 class="ml-card-title">Start from your task</h2>
    <p class="ml-muted-copy">
      Start with the metabolomics fundamentals, pick a short task guide, or
      walk through a public MetaboLights case study.
    </p>

    <div class="ml-route-subhead">Learn metabolomics</div>
    <ul class="ml-route-list">
      <li><a href="articles/intro-to-metabolomics.html"><span>Introduction to metabolomics</span><span aria-hidden="true">&rarr;</span></a></li>
      <li><a href="articles/sample-strategies.html"><span>Choosing the right strategy for your samples</span><span aria-hidden="true">&rarr;</span></a></li>
      <li><a href="articles/analysis-roadmap.html"><span>How metabolomics analysis works, step by step</span><span aria-hidden="true">&rarr;</span></a></li>
    </ul>

    <div class="ml-route-subhead">Short guides</div>
    <ul class="ml-route-list">
      <li><a href="articles/which-table-shape.html"><span>Which shape is my table?</span><span aria-hidden="true">&rarr;</span></a></li>
      <li><a href="articles/from-a-spreadsheet.html"><span>From your spreadsheet</span><span aria-hidden="true">&rarr;</span></a></li>
      <li><a href="articles/two-groups-without-qcs.html"><span>Two groups without pooled QCs</span><span aria-hidden="true">&rarr;</span></a></li>
      <li><a href="articles/reading-your-results.html"><span>Reading your results</span><span aria-hidden="true">&rarr;</span></a></li>
      <li><a href="articles/a-figure-for-a-journal.html"><span>One figure at a journal's size</span><span aria-hidden="true">&rarr;</span></a></li>
      <li><a href="articles/your-methods-paragraph.html"><span>Your Methods paragraph</span><span aria-hidden="true">&rarr;</span></a></li>
      <li><a href="articles/when-mastrolab-says-no.html"><span>When MastroLab says no</span><span aria-hidden="true">&rarr;</span></a></li>
      <li><a href="articles/glossary.html"><span>Glossary</span><span aria-hidden="true">&rarr;</span></a></li>
    </ul>

    <div class="ml-route-footer">
      <a class="ml-route-chip" href="articles/case-study-mtbls79.html">Case study: MTBLS79</a>
      <a class="ml-route-chip" href="articles/case-study-mtbls59.html">Case study: MTBLS59</a>
      <a class="ml-route-chip" href="articles/plot-gallery.html">39-Plot gallery</a>
      <a class="ml-route-chip" href="articles/index.html">All 26 tutorials &amp; guides</a>
      <a class="ml-route-chip" href="reference/index.html">Every function</a>
    </div>
  </div>
</section>

<!-- =====================================================================
     LOGO, CITATION, LICENSE & AUTHORSHIP
     ===================================================================== -->
<section class="ml-card ml-about-strip" aria-label="Citation, license and authorship">
  <div class="ml-about-hex">
    <img src="logo.svg" width="118" height="136" alt="MastroLab hex sticker logo: The Meridian M astrolabe" />
  </div>
  <div class="ml-about-body">
    <div class="ml-eyebrow-plum">Authorship</div>
    <h2 class="ml-card-title-sm">M (Metabolomics) + Astrolabe</h2>
    <p>
      MastroLab was written by <strong>Moutaz Helal</strong> (ORCID
      <a href="https://orcid.org/0000-0002-9561-1669">0000-0002-9561-1669</a>). AI coding
      assistants (Claude by Anthropic, Gemini by Google DeepMind and ChatGPT by OpenAI) were used
      to develop and refactor the package; the author directed and reviewed the work and takes full
      responsibility for it.
    </p>
    <div class="ml-about-links">
      <a href="authors.html">Citation &amp; authors</a>
      <span class="ml-copy-wrap">
        <button type="button" class="ml-bibtex-btn" command="--copy" commandfor="ml-bibtex-src">
          Copy BibTeX
        </button>
        <span class="ml-copy-tip" role="status"></span>
      </span>
      <a href="AUTHORSHIP.html">Authorship &amp; AI use</a>
      <a href="LICENSE.html">MIT license</a>
      <a href="https://github.com/moutazhelal/MastroLab">GitHub source</a>
      <a href="https://github.com/moutazhelal/MastroLab/issues">Report an issue</a>
    </div>
    <pre id="ml-bibtex-src" class="visually-hidden">@Manual{MastroLab,
  title = {MastroLab: Quality Control, Processing and Statistics for Metabolomics},
  author = {Moutaz Helal},
  year = {2026},
  note = {R package version 0.99.0},
  url = {https://github.com/moutazhelal/MastroLab},
}</pre>
  </div>
</section>

</div>
```
