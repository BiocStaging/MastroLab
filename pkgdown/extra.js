/* ============================================================================
   MastroLab website script
   Zero external dependencies.
   ============================================================================ */
(function () {
  "use strict";

  function ready(fn) {
    if (document.readyState === "loading") {
      document.addEventListener("DOMContentLoaded", fn, { once: true });
    } else {
      fn();
    }
  }

  ready(function () {
    // 0. Set type="image/svg+xml" on the favicon.svg link element
    var svgFav = document.querySelector('link[rel="icon"][href*="favicon.svg"]');
    if (svgFav && svgFav.getAttribute("type") !== "image/svg+xml") {
      var cleanFav = document.createElement("link");
      cleanFav.rel = "icon";
      cleanFav.type = "image/svg+xml";
      cleanFav.href = svgFav.getAttribute("href");
      svgFav.replaceWith(cleanFav);
    }

    // 1. Nest navbar logo emblem inside .navbar-brand so clicking it goes home
    var emblem = document.querySelector(".navbar .ml-nav-emblem-wrap");
    var brand = document.querySelector(".navbar .navbar-brand");
    if (emblem && brand && !brand.contains(emblem)) {
      brand.insertBefore(emblem, brand.firstChild);
    }

    // 2. Ensure aria-current="page" is set on active navbar link
    document.querySelectorAll(".navbar .nav-item.active > .nav-link, .navbar .nav-link.active").forEach(function (link) {
      if (!link.hasAttribute("aria-current")) {
        link.setAttribute("aria-current", "page");
      }
    });

    // 2b. Rewrite doi:10... links in main content to https://doi.org/...
    document.querySelectorAll('main a[href^="doi:"]').forEach(function (a) {
      a.href = "https://doi.org/" + a.getAttribute("href").slice(4);
    });

    // 2c. Rewrite README links on root markdown pages to GitHub
    if (document.querySelector(".template-title-body")) {
      var ghBase = "https://github.com/moutazhelal/MastroLab";
      document.querySelectorAll("main a[href]").forEach(function (a) {
        var h = a.getAttribute("href") || "";
        if (h === "README.html" || h === "README.md") {
          a.href = ghBase + "#readme";
        }
      });
    }

    // 3. Accessible Copy Buttons (Invoker Commands + progressive fallback)
    var copyTimers = new WeakMap();
    var lastCopyMsg = "";

    function reportCopy(button, ok) {
      var tip = button.nextElementSibling;
      window.clearTimeout(copyTimers.get(button));
      button.removeAttribute("data-copied");
      button.removeAttribute("data-failed");
      var msg = ok ? "Copied" : "Copy failed";
      if (msg === lastCopyMsg) msg += "\u00A0";
      lastCopyMsg = msg;
      if (tip) tip.textContent = "";
      void button.offsetWidth;
      button.setAttribute(ok ? "data-copied" : "data-failed", "");
      window.requestAnimationFrame(function () {
        if (tip) tip.textContent = msg;
      });
      copyTimers.set(button, window.setTimeout(function () {
        button.removeAttribute("data-copied");
        button.removeAttribute("data-failed");
        if (tip) tip.textContent = "";
      }, 2000));
    }

    function runCopy(button, target) {
      if (!button || !target) return;
      var text = target.matches("input, textarea")
        ? target.value
        : (target.textContent || "").trim();
      if (!text) return;
      if (navigator.clipboard && navigator.clipboard.writeText) {
        navigator.clipboard.writeText(text)
          .then(function () { reportCopy(button, true); })
          .catch(function () { reportCopy(button, false); });
      } else {
        reportCopy(button, false);
      }
    }

    if ("CommandEvent" in window) {
      document.addEventListener("command", function (event) {
        if (event.command === "--copy") {
          runCopy(event.source, event.target);
        }
      }, true);
    } else {
      document.addEventListener("click", function (event) {
        if (event.defaultPrevented) return;
        var btn = event.target.closest('button[command="--copy"]');
        if (!btn) return;
        var tgt = document.getElementById(btn.getAttribute("commandfor"));
        if (tgt) runCopy(btn, tgt);
      });
    }

    // 3b. Install source toggle (GitHub development version <-> Bioconductor after acceptance)
    var installCmd = document.getElementById("ml-install-cmd");
    var installTabs = Array.prototype.slice.call(document.querySelectorAll(".ml-install-tab[data-install-mode]"));
    var INSTALL_CMDS = {
      github: 'install.packages("remotes"); remotes::install_github("moutazhelal/MastroLab")',
      bioc: 'BiocManager::install("MastroLab")'
    };
    installTabs.forEach(function (tab) {
      tab.addEventListener("click", function () {
        var mode = tab.dataset.installMode;
        if (installCmd && INSTALL_CMDS[mode]) {
          installCmd.textContent = INSTALL_CMDS[mode];
        }
        installTabs.forEach(function (t) {
          t.setAttribute("aria-pressed", String(t === tab));
        });
      });
    });

    // 4. Interactive astrolabe widget (drawn from assessRobustness() results on exampleData())
    var mvSvg = document.getElementById("ml-multiverse-svg");
    if (mvSvg && window.MASTROLAB_MULTIVERSE) {
      var SVG_NS = "http://www.w3.org/2000/svg";
      var MV = window.MASTROLAB_MULTIVERSE;
      var PIPES = MV.pipelines;
      var STARS = MV.stars;
      var BG_STARS = MV.background || [];
      var HORIZON_R = 90;
      var LOG_ALPHA = -Math.log10(MV.alpha || 0.05); // 1.30103

      function formatQ(q) {
        if (q === null || q === undefined || isNaN(q)) return "NA";
        if (q < 0.001) return q.toExponential(1).replace("e-0", "e-");
        return q.toFixed(3);
      }

      function formatFC(fc) {
        if (fc === null || fc === undefined || isNaN(fc)) return "NA";
        return (fc >= 0 ? "+" : "") + fc.toFixed(2);
      }

      function qToRadius(q, isSig) {
        var safeQ = Math.max(1e-7, Math.min(1, Number(q) || 1));
        var nlog = -Math.log10(safeQ);
        if (!isSig) {
          var fracIn = Math.min(1, nlog / LOG_ALPHA);
          return 18 + fracIn * 64; // [18, 82], strictly inside HORIZON_R (90)
        }
        var fracOut = Math.min(1, Math.max(0, (nlog - LOG_ALPHA) / 4.2));
        return 98 + fracOut * 31; // [98, 129], strictly outside HORIZON_R (90)
      }

      var svgEl = function (tag, attrs) {
        var el = document.createElementNS(SVG_NS, tag);
        if (attrs) {
          Object.keys(attrs).forEach(function (ak) {
            el.setAttribute(ak, String(attrs[ak]));
          });
        }
        return el;
      };

      // Build static and updatable SVG elements once
      mvSvg.appendChild(svgEl("circle", {
        cx: 180, cy: 180, r: 158,
        fill: "var(--ml-card-bg)", stroke: "var(--ml-dial-ink)", "stroke-width": 2.4
      }));

      // Outer draggable multiverse ring
      var dragRing = svgEl("g", { class: "ml-mv-ring-drag" });
      dragRing.appendChild(svgEl("circle", {
        cx: 180, cy: 180, r: 150,
        fill: "none", stroke: "var(--ml-plum)", "stroke-width": 15, opacity: 0.12
      }));
      for (var ti = 0; ti < 36; ti++) {
        var ang = ((ti * 10) - 90) * Math.PI / 180;
        var maj = ti % 3 === 0;
        var r1 = maj ? 142 : 147;
        dragRing.appendChild(svgEl("line", {
          x1: (180 + r1 * Math.cos(ang)).toFixed(1),
          y1: (180 + r1 * Math.sin(ang)).toFixed(1),
          x2: (180 + 158 * Math.cos(ang)).toFixed(1),
          y2: (180 + 158 * Math.sin(ang)).toFixed(1),
          stroke: "var(--ml-dial-ink)",
          "stroke-width": maj ? 2 : 1,
          opacity: maj ? 0.85 : 0.42
        }));
      }
      // Tactile grip jewel on outer ring
      dragRing.appendChild(svgEl("circle", {
        cx: 180, cy: 23, r: 6.5,
        fill: "var(--ml-plum)", stroke: "var(--ml-card-bg)", "stroke-width": 2.2
      }));
      mvSvg.appendChild(dragRing);

      // Stereographic sky plate & q < 0.05 horizon
      mvSvg.appendChild(svgEl("circle", {
        cx: 180, cy: 180, r: 136,
        fill: "none", stroke: "var(--ml-border-strong)", "stroke-width": 1.1
      }));
      mvSvg.appendChild(svgEl("circle", {
        cx: 180, cy: 180, r: 90,
        fill: "var(--ml-bg-subtle)", "fill-opacity": 0.65,
        stroke: "var(--ml-plum)", "stroke-width": 1.6, "stroke-dasharray": "5 4"
      }));
      var hzLbl = svgEl("text", {
        x: 180, y: 105, "text-anchor": "middle",
        "font-family": "var(--ml-font-mono)", "font-size": 8.6, "font-weight": 700,
        fill: "var(--ml-plum-text)",
        stroke: "var(--ml-card-bg)", "stroke-width": 3, "paint-order": "stroke"
      });
      hzLbl.textContent = "q < 0.05 HORIZON";
      mvSvg.appendChild(hzLbl);

      mvSvg.appendChild(svgEl("circle", {
        cx: 180, cy: 180, r: 50,
        fill: "none", stroke: "var(--ml-border)", "stroke-width": 1
      }));
      mvSvg.appendChild(svgEl("line", {
        x1: 44, y1: 180, x2: 316, y2: 180, stroke: "var(--ml-border)", "stroke-width": 1
      }));
      mvSvg.appendChild(svgEl("line", {
        x1: 180, y1: 44, x2: 180, y2: 316, stroke: "var(--ml-border)", "stroke-width": 1
      }));

      // Alidade sighting needle
      var alidadeArm = svgEl("g", { class: "ml-mv-alidade" });
      alidadeArm.appendChild(svgEl("line", {
        x1: 180, y1: 48, x2: 180, y2: 215,
        stroke: "var(--ml-dial-ink)", "stroke-width": 1.7, "stroke-dasharray": "4 3", opacity: 0.62
      }));
      alidadeArm.appendChild(svgEl("polygon", {
        points: "180,44 176,55 184,55", fill: "var(--ml-dial-ink)", opacity: 0.72
      }));
      mvSvg.appendChild(alidadeArm);

      // Background non-significant star nodes
      var bgNodes = BG_STARS.map(function () {
        var g = svgEl("g", { class: "ml-mv-star-move" });
        g.appendChild(svgEl("circle", { cx: 0, cy: 0, r: 2.7, fill: "var(--ml-dial-muted)", opacity: 0.45 }));
        mvSvg.appendChild(g);
        return g;
      });

      // Featured metabolite star nodes (clickable; dashed ring differentiates pipeline-sensitive hits by shape)
      var starNodes = STARS.map(function (s, idx) {
        var isFragile = s.type === "fragile";
        var col = s.type === "up" ? "var(--ml-teal)" : (s.type === "down" ? "var(--ml-plum)" : "var(--ml-amber)");
        var g = svgEl("g", { class: "ml-mv-star-move ml-mv-star-hit", tabindex: "0", role: "button", "aria-label": "Inspect feature " + s.id });
        var halo = svgEl("circle", { cx: 0, cy: 0, r: 13, fill: col, "fill-opacity": 0.16, stroke: col, "stroke-width": 1.7, "stroke-dasharray": "3 2", opacity: 0 });
        var dotAttrs = { cx: 0, cy: 0, r: 6.4, fill: col, "fill-opacity": isFragile ? 0.1 : 0.32, stroke: col, "stroke-width": 2.5 };
        if (isFragile) dotAttrs["stroke-dasharray"] = "2.4 1.6";
        var dot = svgEl("circle", dotAttrs);
        var lbl = svgEl("text", {
          x: 10, y: 3.5, "font-size": 9.8, "font-weight": 800, fill: "var(--ml-ink)",
          stroke: "var(--ml-card-bg)", "stroke-width": 3, "paint-order": "stroke"
        });
        lbl.textContent = s.id;
        var titleEl = svgEl("title");
        titleEl.textContent = s.id + " \u00b7 " + s.dir + " (" + s.nSig + "/" + s.nPipes + " pipelines)";
        g.appendChild(titleEl);
        g.appendChild(halo);
        g.appendChild(dot);
        g.appendChild(lbl);
        g.addEventListener("click", function (ev) {
          ev.stopPropagation();
          selectedStar = idx;
          renderMultiverse();
        });
        g.addEventListener("keydown", function (ev) {
          if (ev.key === "Enter" || ev.key === " ") {
            ev.preventDefault();
            selectedStar = idx;
            renderMultiverse();
          }
        });
        mvSvg.appendChild(g);
        return { g: g, halo: halo, dot: dot, lbl: lbl };
      });

      // Center astrolabe pivot pin
      mvSvg.appendChild(svgEl("circle", {
        cx: 180, cy: 180, r: 8,
        fill: "var(--ml-card-bg)", stroke: "var(--ml-amber)", "stroke-width": 2.6
      }));
      mvSvg.appendChild(svgEl("circle", { cx: 180, cy: 180, r: 2.8, fill: "var(--ml-dial-ink)" }));

      var pipeIdx = 0;
      var cumulativeDeg = 0;
      var selectedStar = 0;
      var sweepTimer = null;
      var sweepBtn = document.getElementById("ml-sweep-btn");
      var pipeSlider = document.getElementById("ml-pipe-slider");
      var pipePill = document.getElementById("ml-pipe-pill");
      var pipeLabel = document.getElementById("ml-pipe-label") || pipePill;
      var starTitle = document.getElementById("ml-star-title");
      var starStats = document.getElementById("ml-star-stats");
      var starBadge = document.getElementById("ml-star-badge");
      var mvSource = document.getElementById("ml-mv-source");
      if (mvSource && typeof MV.nRobust === "number" && typeof MV.nSensitive === "number") {
        var nAct = typeof MV.nActiveFeatures === "number" ? MV.nActiveFeatures : 90;
        var nTot = typeof MV.nTotalFeatures === "number" ? MV.nTotalFeatures : 110;
        mvSource.innerHTML =
          "Computed with <code>assessRobustness()</code> on <code>exampleData()</code> after QC filtering " +
          "(" + nAct + " of " + nTot + " features): 3 drift &times; 2 normalization &times; 2 imputation methods, " +
          "log transformation &middot; " +
          MV.nRobust + " robust, " + MV.nSensitive + " pipeline-sensitive";
      }

      function starPos(s, p) {
        var sig = Boolean(s.sig[p]);
        var r = qToRadius(s.q[p], sig);
        var fcDelta = (Number(s.fc[p]) - Number(s.medianFc)) * 12;
        var deg = s.theta + fcDelta;
        var rad = (deg - 90) * Math.PI / 180;
        return { x: 180 + r * Math.cos(rad), y: 180 + r * Math.sin(rad), r: r, sig: sig };
      }

      function renderMultiverse() {
        dragRing.style.transform = "rotate(" + cumulativeDeg + "deg)";
        BG_STARS.forEach(function (b, i) {
          var qv = b.q ? b.q[pipeIdx] : 0.7;
          // A feature not tested in this pipeline (q missing) is not drawn.
          if (qv === null || qv === undefined) {
            bgNodes[i].style.display = "none";
            return;
          }
          bgNodes[i].style.display = "";
          var r = qToRadius(qv, false);
          var rad = (b.theta - 90) * Math.PI / 180;
          bgNodes[i].style.transform = "translate(" + (180 + r * Math.cos(rad)).toFixed(1) + "px," + (180 + r * Math.sin(rad)).toFixed(1) + "px)";
        });

        var selPos = null;
        STARS.forEach(function (s, idx) {
          var pos = starPos(s, pipeIdx);
          if (idx === selectedStar) selPos = pos;
          var sig = pos.sig;
          var node = starNodes[idx];
          node.g.style.transform = "translate(" + pos.x.toFixed(1) + "px," + pos.y.toFixed(1) + "px)";
          node.g.style.opacity = sig ? "1" : "0.48";
          node.dot.setAttribute("r", sig ? "6.2" : "4.3");
          node.dot.setAttribute("stroke-width", sig ? "2.4" : "1.5");
          node.halo.setAttribute("opacity", idx === selectedStar ? "1" : "0");
          var inwardRight = pos.x < 180;
          node.lbl.setAttribute("x", inwardRight ? "10" : "-10");
          node.lbl.setAttribute("text-anchor", inwardRight ? "start" : "end");
          node.lbl.setAttribute("fill", sig ? "var(--ml-ink)" : "var(--ml-muted)");
        });

        if (selPos) {
          var aDeg = Math.atan2(selPos.y - 180, selPos.x - 180) * 180 / Math.PI + 90;
          alidadeArm.style.transform = "rotate(" + aDeg.toFixed(1) + "deg)";
        }

        var pipeObj = PIPES[pipeIdx];
        if (pipeLabel && pipeObj) pipeLabel.textContent = pipeObj.label;
        if (pipeSlider) pipeSlider.value = String(pipeIdx);

        var st = STARS[selectedStar];
        var isRobust = st.type !== "fragile";
        var curSig = Boolean(st.sig[pipeIdx]);
        if (starTitle) starTitle.textContent = st.id + " \u00b7 " + st.dir;
        if (starStats) {
          starStats.textContent = "log2FC " + formatFC(st.fc[pipeIdx]) + " \u00b7 q = " + formatQ(st.q[pipeIdx]) +
            (curSig ? " (sig)" : " (n.s.)");
        }
        if (starBadge) {
          starBadge.textContent = st.nSig + "/" + st.nPipes + " pipelines \u00b7 " + (isRobust ? "Robust" : "Sensitive");
          starBadge.classList.toggle("ml-star-robust", isRobust);
          starBadge.classList.toggle("ml-star-fragile", !isRobust);
        }
      }

      function stopSweep() {
        if (sweepTimer) {
          window.clearInterval(sweepTimer);
          sweepTimer = null;
        }
        if (sweepBtn) sweepBtn.textContent = "Sweep all 12";
        if (pipePill) pipePill.setAttribute("data-paused", "true");
      }

      function startSweep() {
        stopSweep();
        if (sweepBtn) sweepBtn.textContent = "Pause sweep";
        if (pipePill) pipePill.removeAttribute("data-paused");
        sweepTimer = window.setInterval(function () {
          pipeIdx = (pipeIdx + 1) % 12;
          cumulativeDeg += 30;
          renderMultiverse();
        }, 1250);
      }

      function toggleSweep() {
        if (sweepTimer) stopSweep();
        else startSweep();
      }

      if (sweepBtn) {
        sweepBtn.addEventListener("click", toggleSweep);
      }
      if (pipePill && pipePill.tagName === "BUTTON") {
        pipePill.addEventListener("click", toggleSweep);
      }

      var draggedRing = false;
      mvSvg.addEventListener("click", function () {
        if (draggedRing) {
          draggedRing = false;
          return;
        }
        toggleSweep();
      });

      if (pipeSlider) {
        pipeSlider.addEventListener("input", function () {
          stopSweep();
          pipeIdx = Number(pipeSlider.value);
          cumulativeDeg = pipeIdx * 30;
          renderMultiverse();
        });
      }

      // Direct pointer drag on the outer multiverse ring
      dragRing.addEventListener("pointerdown", function (ev) {
        draggedRing = true;
        stopSweep();
        dragRing.classList.add("is-dragging");
        if (dragRing.setPointerCapture) dragRing.setPointerCapture(ev.pointerId);
        var onMove = function (e) {
          var rect = mvSvg.getBoundingClientRect();
          var cx = rect.left + rect.width / 2;
          var cy = rect.top + rect.height / 2;
          var deg = Math.atan2(e.clientY - cy, e.clientX - cx) * 180 / Math.PI + 90;
          if (deg < 0) deg += 360;
          var next = Math.round(deg / 30) % 12;
          cumulativeDeg = deg;
          if (next !== pipeIdx) pipeIdx = next;
          renderMultiverse();
        };
        var onUp = function () {
          dragRing.classList.remove("is-dragging");
          cumulativeDeg = pipeIdx * 30;
          renderMultiverse();
          window.removeEventListener("pointermove", onMove);
          window.removeEventListener("pointerup", onUp);
        };
        window.addEventListener("pointermove", onMove);
        window.addEventListener("pointerup", onUp);
      });

      renderMultiverse();

      // Play sweep by default unless user prefers reduced motion
      var reduceMQ = window.matchMedia && window.matchMedia("(prefers-reduced-motion: reduce)");
      if (!reduceMQ || !reduceMQ.matches) {
        startSweep();
      } else if (sweepBtn) {
        sweepBtn.textContent = "Sweep all 12";
      }
      if (reduceMQ && reduceMQ.addEventListener) {
        reduceMQ.addEventListener("change", function (e) {
          if (e.matches) stopSweep();
        });
      }
    }

    // 5. House figure styles ("mastro" <-> "ring" across 3 figure families)
    var studioImg = document.getElementById("ml-studio-img");
    var studioCode = document.getElementById("ml-studio-code");
    var studioNote = document.getElementById("ml-studio-note");
    var studioPanel = document.getElementById("ml-figure-tabpanel");
    var styleBtns = Array.prototype.slice.call(document.querySelectorAll(".ml-style-btn[data-fig-style]"));
    var famTabs = Array.prototype.slice.call(document.querySelectorAll(".ml-family-tabs [role='tab']"));

    var STUDIO_STATE = { style: "mastro", family: "discovery" };

    var STUDIO_DATA = {
      discovery: {
        mastro: {
          src: "figures/showcase-discovery-mastro.png",
          alt: "MastroLab PCA scores and limma volcano plot in the default mastro house style",
          code: 'patchwork::wrap_plots(plotScores(exPCA, samples = "study"), plotVolcano(ex))',
          note: "Floating axes, plum rule kicker, solid black-edged points, and dashed fold-change lines."
        },
        ring: {
          src: "figures/showcase-discovery-ring.png",
          alt: "MastroLab PCA scores and limma volcano plot in the ring house style",
          code: 'patchwork::wrap_plots(plotScores(exPCA, samples = "study", style = "ring"), plotVolcano(ex, style = "ring"))',
          note: "Plum tag kickers, tinted discs inside colored rings, and a shaded fold-change band."
        }
      },
      forms: {
        mastro: {
          src: "figures/showcase-forms-mastro.png",
          alt: "MastroLab feature distribution and PCA scree plot in the default mastro house style",
          code: 'patchwork::wrap_plots(plotFeature(ex, "M0013", group = "group"), plotScree(exPCA))',
          note: "Median & IQR bars beside raw points on the left; single-series lollipops on the right."
        },
        ring: {
          src: "figures/showcase-forms-ring.png",
          alt: "MastroLab feature distribution with ringed points and a median bar, and rounded PCA scree bars, in the ring house style",
          code: 'patchwork::wrap_plots(plotFeature(ex, "M0013", group = "group", style = "ring"), plotScree(exPCA, style = "ring"))',
          note: "Ringed points with a median bar on the left (a rain cloud needs 8 values in every group); dome-capped bars holding values on the right."
        }
      },
      robustness: {
        mastro: {
          src: "figures/showcase-robustness-mastro.png",
          alt: "MastroLab pipeline overlap heatmap and stage variance attribution in the default mastro house style",
          code: "patchwork::wrap_plots(plotPipelineOverlap(exRob), plotStageVariance(exRob))",
          note: "Spaced plasma heatmap cards without axis lines on the left; stage variance lollipops on the right."
        },
        ring: {
          src: "figures/showcase-robustness-ring.png",
          alt: "MastroLab scaled-disc pipeline overlap and rounded stage variance bars in the ring house style",
          code: 'patchwork::wrap_plots(plotPipelineOverlap(exRob, style = "ring"), plotStageVariance(exRob, style = "ring"))',
          note: "Scaled colored discs repeating Jaccard overlap by size on the left; rounded variance bars on the right."
        }
      }
    };

    function updateStudio() {
      if (!studioImg) return;
      var entry = STUDIO_DATA[STUDIO_STATE.family][STUDIO_STATE.style];
      studioImg.src = entry.src;
      studioImg.alt = entry.alt;
      if (studioCode) studioCode.textContent = entry.code;
      if (studioNote) studioNote.textContent = entry.note;

      styleBtns.forEach(function (b) {
        b.setAttribute("aria-pressed", String(b.dataset.figStyle === STUDIO_STATE.style));
      });
      famTabs.forEach(function (t) {
        var sel = t.dataset.figFamily === STUDIO_STATE.family;
        t.setAttribute("aria-selected", String(sel));
        t.tabIndex = sel ? 0 : -1;
        if (sel && studioPanel) {
          studioPanel.setAttribute("aria-labelledby", t.id);
        }
      });
    }

    styleBtns.forEach(function (btn) {
      btn.addEventListener("click", function () {
        STUDIO_STATE.style = btn.dataset.figStyle;
        updateStudio();
      });
    });

    famTabs.forEach(function (tab, idx) {
      tab.addEventListener("click", function () {
        STUDIO_STATE.family = tab.dataset.figFamily;
        updateStudio();
      });
      tab.addEventListener("keydown", function (e) {
        var next = null;
        if (e.key === "ArrowRight") next = (idx + 1) % famTabs.length;
        else if (e.key === "ArrowLeft") next = (idx - 1 + famTabs.length) % famTabs.length;
        else if (e.key === "Home") next = 0;
        else if (e.key === "End") next = famTabs.length - 1;
        if (next !== null) {
          e.preventDefault();
          STUDIO_STATE.family = famTabs[next].dataset.figFamily;
          updateStudio();
          famTabs[next].focus();
        }
      });
    });

    // Warm-preload alternate figure PNGs once idle so toggles feel instant
    if (studioImg) {
      var preload = function () {
        Object.keys(STUDIO_DATA).forEach(function (fam) {
          ["mastro", "ring"].forEach(function (st) {
            var im = new Image();
            im.src = STUDIO_DATA[fam][st].src;
          });
        });
      };
      if (window.requestIdleCallback) window.requestIdleCallback(preload);
      else window.setTimeout(preload, 600);
    }

    // 6. R Pipeline <-> methodsText(ex) Ledger Toggle
    var ledgerBtns = Array.prototype.slice.call(document.querySelectorAll(".ml-ledger-btn[data-ledger]"));
    var ledgerCode = document.getElementById("ml-ledger-code");
    var ledgerMethods = document.getElementById("ml-ledger-methods");
    ledgerBtns.forEach(function (btn) {
      btn.addEventListener("click", function () {
        var showMethods = btn.dataset.ledger === "methods";
        if (ledgerCode) ledgerCode.hidden = showMethods;
        if (ledgerMethods) ledgerMethods.hidden = !showMethods;
        ledgerBtns.forEach(function (b) {
          b.setAttribute("aria-pressed", String(b === btn));
        });
      });
    });

    // 7. Keyboard-focusable scroll wrappers for wide data tables
    document.querySelectorAll(".template-article main table, .template-reference-topic main table").forEach(function (tbl, idx) {
      if (tbl.closest(".ml-table-scroll")) return;
      var wrap = document.createElement("div");
      wrap.className = "ml-table-scroll";
      wrap.setAttribute("tabindex", "0");
      wrap.setAttribute("role", "region");
      var prevH = tbl.previousElementSibling;
      if (prevH && /^H[2-6]$/.test(prevH.tagName) && prevH.id) {
        wrap.setAttribute("aria-labelledby", prevH.id);
      } else {
        wrap.setAttribute("aria-label", "Scrollable data table " + (idx + 1));
      }
      tbl.parentNode.insertBefore(wrap, tbl);
      wrap.appendChild(tbl);
    });

    // 8. Interactive Filter Bar on articles/method-reference.html (the registered methods)
    var methodHeading = document.getElementById("summary-tables-by-pipeline-stage");
    var methodSec = methodHeading ? (methodHeading.closest(".section.level2") || methodHeading.parentElement) : null;
    if (methodSec) {
      var stageDefs = [
        { key: "all", label: "All stages" },
        { key: "drift", label: "Drift" },
        { key: "batch", label: "Batch" },
        { key: "normalization", label: "Normalization" },
        { key: "transformation", label: "Transformation" },
        { key: "imputation", label: "Imputation" },
        { key: "scaling", label: "Scaling" }
      ];
      var reqDefs = [
        { key: "all", label: "Any requirement" },
        { key: "no-qc", label: "No QC needed" },
        { key: "qc", label: "Can use pooled QCs" },
        { key: "is", label: "Uses internal standards" },
        { key: "label-free", label: "Label-free only" }
      ];

      var stageSections = Array.prototype.slice.call(methodSec.querySelectorAll(".section.level3"));
      var records = [];

      stageSections.forEach(function (sec) {
        var heading = sec.querySelector("h3");
        var hText = heading ? heading.textContent.toLowerCase() : "";
        var stageKey = "other";
        if (hText.indexOf("drift") !== -1) stageKey = "drift";
        else if (hText.indexOf("batch") !== -1) stageKey = "batch";
        else if (hText.indexOf("normaliz") !== -1) stageKey = "normalization";
        else if (hText.indexOf("transform") !== -1) stageKey = "transformation";
        else if (hText.indexOf("imput") !== -1) stageKey = "imputation";
        else if (hText.indexOf("scal") !== -1) stageKey = "scaling";

        var tbl = sec.querySelector("table");
        if (!tbl) return;
        var headers = Array.prototype.slice.call(tbl.querySelectorAll("thead th")).map(function (th) {
          return th.textContent.trim().toLowerCase();
        });
        var idIdx = headers.indexOf("id");
        var reqIdx = headers.indexOf("requires");
        var qcReqIdx = headers.indexOf("qcrequirement");
        var lblIdx = headers.indexOf("useslabels");
        var isIdx = headers.indexOf("ismode");

        Array.prototype.slice.call(tbl.querySelectorAll("tbody tr")).forEach(function (tr) {
          var tds = Array.prototype.slice.call(tr.querySelectorAll("td"));
          var cells = tds.map(function (td) { return td.textContent.trim(); });
          var idVal = idIdx >= 0 ? (cells[idIdx] || "") : "";
          if (idIdx >= 0 && idVal && tds[idIdx]) {
            var cardId = "card-" + stageKey + "-" + idVal;
            if (document.getElementById(cardId)) {
              var link = document.createElement("a");
              link.className = "ml-method-id-link";
              link.href = "#" + cardId;
              link.textContent = idVal;
              tds[idIdx].textContent = "";
              tds[idIdx].appendChild(link);
            }
          }
          var reqVal = reqIdx >= 0 ? (cells[reqIdx] || "").toLowerCase() : "";
          var qcReqVal = qcReqIdx >= 0 ? (cells[qcReqIdx] || "").toLowerCase() : "";
          var usesLabels = lblIdx >= 0 ? (cells[lblIdx] || "").toLowerCase() === "true" : false;
          var isMode = isIdx >= 0 ? (cells[isIdx] || "").toLowerCase() : "";
          var noQC = qcReqVal ? (qcReqVal !== "required") : !/\bpooledqc(perbatch)?\b/.test(reqVal);
          var usesQC = qcReqVal ? (qcReqVal !== "none") : /\bpooledqc(perbatch)?\b/.test(reqVal);
          var needsIS = /\binternalstandards\b/.test(reqVal) || isMode === "source";
          records.push({
            sec: sec,
            tr: tr,
            stage: stageKey,
            text: (cells.join(" ") + " " + stageKey).toLowerCase(),
            noQC: noQC,
            usesQC: usesQC,
            needsIS: needsIS,
            usesLabels: usesLabels
          });
        });
      });

      if (records.length > 0) {
        var bar = document.createElement("div");
        bar.className = "ml-method-filter";
        bar.setAttribute("role", "search");
        bar.setAttribute("aria-label", "Filter registered MastroLab methods");

        var searchRow = document.createElement("div");
        searchRow.className = "ml-mf-top";
        var searchInput = document.createElement("input");
        searchInput.type = "search";
        searchInput.className = "ml-mf-input";
        searchInput.placeholder = "Filter " + records.length + " methods by ID, name, scale, grade, or requirement...";
        searchInput.setAttribute("aria-label", "Filter registered methods");
        var countOut = document.createElement("span");
        countOut.className = "ml-mf-count";
        countOut.setAttribute("role", "status");
        searchRow.appendChild(searchInput);
        searchRow.appendChild(countOut);

        var stageRow = document.createElement("div");
        stageRow.className = "ml-mf-chips";
        stageRow.setAttribute("role", "group");
        stageRow.setAttribute("aria-label", "Filter by pipeline stage");

        var reqRow = document.createElement("div");
        reqRow.className = "ml-mf-chips";
        reqRow.setAttribute("role", "group");
        reqRow.setAttribute("aria-label", "Filter by data requirement");

        var activeStage = "all";
        var activeReq = "all";

        function makeChip(def, group, onSelect) {
          var b = document.createElement("button");
          b.type = "button";
          b.className = "ml-mf-chip";
          b.dataset.key = def.key;
          b.setAttribute("aria-pressed", String(def.key === "all"));
          b.textContent = def.label;
          b.addEventListener("click", function () {
            onSelect(def.key);
            Array.prototype.slice.call(group.querySelectorAll(".ml-mf-chip")).forEach(function (other) {
              other.setAttribute("aria-pressed", String(other === b));
            });
            applyFilter();
          });
          return b;
        }

        stageDefs.forEach(function (d) {
          stageRow.appendChild(makeChip(d, stageRow, function (k) { activeStage = k; }));
        });
        reqDefs.forEach(function (d) {
          reqRow.appendChild(makeChip(d, reqRow, function (k) { activeReq = k; }));
        });

        bar.appendChild(searchRow);
        bar.appendChild(stageRow);
        bar.appendChild(reqRow);

        var secH2 = methodSec.querySelector("h2");
        if (secH2 && secH2.nextSibling) {
          methodSec.insertBefore(bar, secH2.nextSibling);
        } else {
          methodSec.insertBefore(bar, methodSec.firstChild);
        }

        function applyFilter() {
          var q = searchInput.value.trim().toLowerCase();
          var visibleBySec = new Map();
          var shown = 0;

          records.forEach(function (rec) {
            var okStage = activeStage === "all" || rec.stage === activeStage;
            var okReq = true;
            if (activeReq === "no-qc") okReq = rec.noQC;
            else if (activeReq === "qc") okReq = rec.usesQC;
            else if (activeReq === "is") okReq = rec.needsIS;
            else if (activeReq === "label-free") okReq = !rec.usesLabels;
            var okQuery = !q || rec.text.indexOf(q) !== -1;
            var show = okStage && okReq && okQuery;
            rec.tr.hidden = !show;
            if (show) {
              shown += 1;
              visibleBySec.set(rec.sec, (visibleBySec.get(rec.sec) || 0) + 1);
            }
          });

          stageSections.forEach(function (sec) {
            sec.hidden = !visibleBySec.get(sec);
          });

          countOut.textContent = "Showing " + shown + " of " + records.length + " methods";
        }

        searchInput.addEventListener("input", applyFilter);
        applyFilter();
      }
    }
  });
})();
