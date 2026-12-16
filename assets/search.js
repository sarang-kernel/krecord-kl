
(function(){
  var box=document.getElementById('q'), out=document.getElementById('search-results'), root=document.body.getAttribute('data-root');
  if(!box) return;
  function esc(s){return s.replace(/[&<>]/g,function(c){return {'&':'&amp;','<':'&lt;','>':'&gt;'}[c];});}
  function run(){
    var q=box.value.toLowerCase().trim(); if(q.length<2){out.style.display='none'; return;}
    var words=q.split(/\s+/), hits=[];
    for(var i=0;i<SEARCH.length;i++){
      var d=SEARCH[i], t=d.t.toLowerCase(), x=d.x, score=0, ok=true;
      for(var j=0;j<words.length;j++){ var w=words[j];
        if(t.indexOf(w)>=0) score+=10; else if(d.h.toLowerCase().indexOf(w)>=0) score+=4; else if(x.indexOf(w)>=0) score+=1; else {ok=false;break;} }
      if(ok) hits.push([score,d]);
    }
    hits.sort(function(a,b){return b[0]-a[0];});
    var html=''; for(var k=0;k<Math.min(hits.length,40);k++){ var d=hits[k][1], p=d.x.indexOf(words[0]), snip='';
      if(p>=0){ snip=d.x.substring(Math.max(0,p-60),p+120); }
      html+='<a href="'+root+d.u+'"><b>'+esc(d.t)+'</b><small>'+esc(d.p)+'</small>'+(snip?'<small>…'+esc(snip)+'…</small>':'')+'</a>'; }
    if(!hits.length) html='<a><small>No page contains all of these words.</small></a>';
    out.innerHTML=html; out.style.display='block';
  }
  box.addEventListener('input',run);
  box.addEventListener('keydown',function(e){ if(e.key==='Escape'){out.style.display='none';} if(e.key==='Enter'){var a=out.querySelector('a[href]'); if(a) location.href=a.href;} });
  document.addEventListener('click',function(e){ if(!document.getElementById('search').contains(e.target)) out.style.display='none'; });
})();
