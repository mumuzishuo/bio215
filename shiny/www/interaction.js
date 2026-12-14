// Keep the top-level navigation predictable on phones and for keyboard users.
document.addEventListener('DOMContentLoaded', () => {
  // A swipe scrolls the matrix. A tap still shows Plotly's cell tooltip.
  document.querySelectorAll('.matrix-scroll').forEach(matrix => {
    matrix.addEventListener('touchstart', event => {
      if (matrix.scrollWidth > matrix.clientWidth) event.stopPropagation();
    }, {capture:true, passive:true});
  });
  const menu = document.querySelector('#main_nav');
  const toggler = document.querySelector('.navbar-toggle, .navbar-toggler');
  if (toggler) toggler.setAttribute('aria-label','Toggle navigation');
  if (window.jQuery && menu) {
    window.jQuery(menu).on('shown.bs.tab', (event) => {
      if (!menu.contains(event.target)) return;
      const foldMenu = () => {
        const open = document.querySelector('.navbar-collapse.show');
        if (open && toggler && toggler.offsetWidth) toggler.click();
      };
      const expanding = document.querySelector('.navbar-collapse.collapsing');
      if (expanding) expanding.addEventListener('transitionend', foldMenu, {once:true});
      else foldMenu();
      window.scrollTo(0, 0);
      window.setTimeout(() => window.dispatchEvent(new Event('resize')), 160);
    });
  }
});

// Export only the plot in this card, with readable axes even on a narrow screen.
document.addEventListener('click', async (event) => {
  const button = event.target.closest('.export-chart');
  if (!button) return;
  const chart = button.closest('.viz-card').querySelector('.js-plotly-plot');
  if (!chart || !chart.data || !chart.data.length || chart.classList.contains('shiny-output-error')) {
    Shiny.showNotification('A chart with data is needed before export.', {type:'message'});
    return;
  }
  if (chart.classList.contains('recalculating')) {
    Shiny.showNotification('Wait for the chart to finish updating.', {type:'message'});
    return;
  }
  button.disabled = true;
  const target = document.createElement('div');
  target.style.cssText = 'position:fixed;left:-12000px;top:0;visibility:hidden;pointer-events:none';
  document.body.appendChild(target);
  try {
    const title = button.closest('.chart-head').querySelector('h3').textContent;
    const header = document.querySelector('#visual_count')?.textContent || '';
    const n = header.match(/[0-9,]+/g)?.[0] || '';
    const full = 'METABRIC · 1,904 patients';
    const test = 'METABRIC · 381 held-out patients';
    const selected = 'METABRIC · ' + n + ' selected patients';
    const subtitle = {
      overview_er: full, overview_cohorts: full,
      overview_density: full, overview_mut: full,
      profile_plot: selected + ' · Median mRNA z-score',
      correlation_plot: selected + ' · Spearman correlation',
      mutation_er: document.querySelector('#mutation_groups')?.textContent || selected,
      mutation_rank: selected + ' · Patients with a nonzero annotation',
      importance_plot: test + ' · Mean ± SD across 100 permutations',
      roc_plot: test, confusion_plot: test + ' · Cutoff 0.545', test_scores: test
    }[chart.id] || selected;
    const data = JSON.parse(JSON.stringify(chart.data));
    const layout = JSON.parse(JSON.stringify(chart.layout));
    const side = chart.id === 'correlation_plot' ? 790 : 570;
    const width = Math.max(850,chart.clientWidth);
    const height = Math.max(side,chart.clientHeight + 100);
    Object.assign(layout, {autosize:false,width,height,paper_bgcolor:'#fff',plot_bgcolor:'#fff',
      title:{text:'<b>'+title+'</b><br><span style="font-size:14px;color:#536b7d">'+subtitle+'</span>',
             x:0.045,y:0.96,xanchor:'left',yanchor:'top',font:{size:23,color:'#132d43'}}});
    layout.margin = {...layout.margin,t:105+(layout.showlegend ? 35 : 0),r:55,l:95};
    if (chart.id === 'overview_cohorts') {
      layout.showlegend=true;
      layout.margin.t=140;
      data.forEach(trace=>{trace.name='ER '+trace.name.toLowerCase()});
    }
    if (chart.id === 'overview_er') {
      data[0].textinfo='label+percent+value';
      data[0].textposition='outside';
      data[0].hole=0.62;
    }
    if (chart.id === 'correlation_plot') {
      layout.xaxis.tickmode='array';
      layout.xaxis.tickvals=data[0].x;
      layout.xaxis.ticktext=data[0].x;
    }
    await Plotly.newPlot(target,data,layout,{staticPlot:true});
    await Plotly.downloadImage(target,{format:'png',filename:'METABRIC_' + chart.id,width,height,scale:2});
  } catch (error) {
    Shiny.showNotification('The image could not be saved. Wait for the plot to finish drawing and try again.', {type:'error'});
  } finally {
    Plotly.purge(target);
    target.remove();
    button.disabled = false;
  }
});
