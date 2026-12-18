(function () {
  'use strict';

  var CHAPTER_ORDER = [
    { file: 'index.html', label: 'Cover' },
    { file: 'introduction.html', label: 'Introduction · How to Use' },
    { file: '01_consumer_producer_welfare.html', label: '01 Consumer, Producer & Welfare' },
    { file: '02_game_theory.html', label: '02 Game Theory' },
    { file: '03_information_mechanism_design.html', label: '03 Information & Mechanism Design' },
    { file: '04_pricing_imperfect_competition.html', label: '04 Pricing & Imperfect Competition' },
    { file: '05_production_technology_firm.html', label: '05 Production, Technology & the Firm' },
    { file: '06_networks_social_learning.html', label: '06 Networks, Social Learning & Collective Action' },
    { file: '07_m_estimation_nonlinear_regression.html', label: '07 M-Estimation & Nonlinear Regression' },
    { file: '08_maximum_likelihood.html', label: '08 Maximum Likelihood' },
    { file: '09_gmm_minimum_distance.html', label: '09 GMM & Minimum Distance' },
    { file: '10_inference.html', label: '10 Inference: Bootstrap & Clustering' },
    { file: '11_iv_system_estimation.html', label: '11 Instrumental Variables & System Estimation' },
    { file: '12_linear_panel_fe_re.html', label: '12 Linear Panels: FE, RE, FD & CRE' },
    { file: '13_dynamic_panel.html', label: '13 Dynamic Panels' },
    { file: '14_binary_multinomial_response.html', label: '14 Binary & Multinomial Response Models' },
    { file: '15_quantile_regression.html', label: '15 Quantile Regression' },
    { file: '16_nonparametrics.html', label: '16 Nonparametrics & Semiparametrics' },
    { file: '17_potential_outcomes.html', label: '17 Potential Outcomes & Selection' },
    { file: '18_research_design_architecture.html', label: '18 Research Design' },
    { file: '19_measurement_digital_traces.html', label: '19 Measurement & Digital Traces' },
    { file: '20_iv_late_mte.html', label: '20 IV: LATE & MTE' },
    { file: '21_did_event_studies.html', label: '21 DiD & Event Studies' },
    { file: '22_did_beyond_binary.html', label: '22 DiD II: Non-Binary Treatments' },
    { file: '23_regression_discontinuity.html', label: '23 Regression Discontinuity' },
    { file: '24_synthetic_control_factor_models.html', label: '24 Synthetic Control & Panel Factor Models' },
    { file: '25_sensitivity_partial_identification.html', label: '25 Sensitivity & Partial Identification' },
    { file: '26_causal_ml_dml.html', label: '26 Causal ML & DML' },
    { file: '27_digital_experimentation.html', label: '27 Digital Experimentation' },
    { file: '28_interference_marketplace_experiments.html', label: '28 Interference & Marketplace Experiments' },
    { file: '29_discrete_choice.html', label: '29 Discrete Choice & Mixed Logit' },
    { file: '30_demand_blp.html', label: '30 Demand Estimation & BLP' },
    { file: '31_supply_markups_mergers.html', label: '31 Supply, Markups & Mergers' },
    { file: '32_entry_partial_id.html', label: '32 Entry & Partial Identification' },
    { file: '33_dynamic_structural.html', label: '33 Dynamic Structural Models' },
    { file: '34_platforms_networks.html', label: '34 Platforms & Network Effects' },
    { file: '35_search_advertising.html', label: '35 Search, Advertising & Experience Goods' },
    { file: '36_ai_algorithms_data.html', label: '36 AI, Adoption & Data Economics' },
    { file: '37_quick_reference.html', label: '37 Quick Reference & Tools' }
  ];

  function chapterLink(chapter, direction, label) {
    var link = document.createElement('a');
    link.className = 'nav-' + direction;
    link.href = chapter.file;

    var directionText = document.createElement('div');
    directionText.className = 'nav-dir';
    directionText.textContent = label;

    var title = document.createElement('div');
    title.className = 'nav-title';
    title.textContent = chapter.label;

    link.appendChild(directionText);
    link.appendChild(title);
    return link;
  }

  function buildChapterNav() {
    var main = document.querySelector('.main-content');
    if (!main) return;

    var currentFile = location.pathname.split('/').pop() || 'index.html';
    var currentIndex = CHAPTER_ORDER.findIndex(function (chapter) {
      return chapter.file === currentFile;
    });
    if (currentIndex < 1) return;

    var nav = document.createElement('nav');
    nav.className = 'chapter-nav';
    nav.setAttribute('aria-label', 'Chapter navigation');

    if (currentIndex > 0) {
      nav.appendChild(chapterLink(CHAPTER_ORDER[currentIndex - 1], 'prev', 'Previous'));
    }
    if (currentIndex < CHAPTER_ORDER.length - 1) {
      nav.appendChild(chapterLink(CHAPTER_ORDER[currentIndex + 1], 'next', 'Next'));
    }

    var footer = main.querySelector('.page-footer');
    if (footer) footer.parentNode.insertBefore(nav, footer);
    else main.appendChild(nav);
  }

  function buildNotesTopbar() {
    if (document.querySelector('.notes-topbar')) return;
    var topbar = document.createElement('div');
    topbar.className = 'notes-topbar';
    topbar.innerHTML = '<a class="notes-home" href="https://bobbyzhong10.github.io/">← Yunzhou (Bobby) Zhong</a><div class="notes-topbar__right"><a href="https://bobbyzhong10.github.io/notes/">Research Notes</a><button id="theme-toggle" class="notes-theme-toggle" type="button" aria-label="Toggle theme"><span></span></button></div>';
    document.body.insertBefore(topbar, document.body.firstChild);
  }

  function bindThemeToggle() {
    var button = document.getElementById('theme-toggle');
    if (!button || button.dataset.bound) return;
    button.dataset.bound = 'true';
    button.addEventListener('click', function () {
      var next = document.documentElement.getAttribute('data-theme') === 'dark' ? 'light' : 'dark';
      document.documentElement.setAttribute('data-theme', next);
      try { localStorage.setItem('theme', next); } catch (e) { /* ignore */ }
    });
  }

  function setupMobileSidebar() {
    var sidebar = document.querySelector('.sidebar');
    if (!sidebar || sidebar.querySelector('.notes-nav-toggle')) return;

    var button = document.createElement('button');
    button.className = 'notes-nav-toggle';
    button.type = 'button';
    button.textContent = 'Contents & chapters';
    button.setAttribute('aria-expanded', 'false');
    var anchor = sidebar.querySelector('.sidebar-subtitle') || sidebar.querySelector('.sidebar-title');
    anchor.insertAdjacentElement('afterend', button);

    var media = window.matchMedia('(max-width: 860px)');
    function setCompactMode() {
      if (media.matches) {
        sidebar.classList.add('is-collapsed');
        button.setAttribute('aria-expanded', 'false');
      } else {
        sidebar.classList.remove('is-collapsed');
        button.setAttribute('aria-expanded', 'true');
      }
    }
    button.addEventListener('click', function () {
      var collapsed = sidebar.classList.toggle('is-collapsed');
      button.setAttribute('aria-expanded', String(!collapsed));
    });
    setCompactMode();
    if (media.addEventListener) media.addEventListener('change', setCompactMode);
    else media.addListener(setCompactMode);
  }

  document.addEventListener('DOMContentLoaded', function () {
    buildNotesTopbar();
    bindThemeToggle();
    setupMobileSidebar();
    buildChapterNav();
  });
}());
