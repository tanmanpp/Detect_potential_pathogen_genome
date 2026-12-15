const assert = require('node:assert/strict');
const fs = require('node:fs');
const vm = require('node:vm');
const html = fs.readFileSync('web/index.html', 'utf8');
const script = html.split('<script>')[1].split('</script>')[0];
class Element {
  constructor() { this.children = []; this.textContent = ''; this.hidden = false; this.classList = {add(){}, remove(){}}; }
  append(...items) { this.children.push(...items); }
  appendChild(item) { this.append(item); }
  replaceChildren() { this.children = []; }
}
const elements = new Map();
const element = id => { if (!elements.has(id)) elements.set(id, new Element()); return elements.get(id); };
const payload = (id, status, log) => ({id, sample_id:id, status, job_type:'detect', outdir:'root', final_dir:`root/${id}/final_results`, logs:{pipeline:log}, files:[]});
const jobs = {a:payload('a','running','sample A log'), b:payload('b','queued','')};
const calls = [];
const context = {
  document:{getElementById:element, querySelectorAll:()=>[], createElement:()=>new Element(), createTextNode:text=>text},
  currentBatchId:'batch', currentJobId:null, currentJobStatus:null, followBatchJob:true, batchActive:true, pollTimer:null,
  detectMode:element('mode'), jobMeta:element('meta'), logBox:element('log'), filesBox:element('files'),
  setStatus:status=>{context.status=status;}, showError:message=>{context.error=message;}, humanSize:()=>'',
  clearTimeout:()=>{}, setTimeout:()=>1,
  fetch:async url=>{calls.push(url); return {ok:true,json:async()=>jobs[url.split('/').pop()]};},
};
vm.createContext(context);
vm.runInContext(script.slice(script.indexOf('    async function refreshJob('), script.indexOf('    async function submitJob(')) + script.slice(script.indexOf('    function renderBatch('), script.indexOf('    async function refreshBatch(')), context);
const tick = () => new Promise(resolve=>setImmediate(resolve));
const batch = () => ({status:'running',completed:0,total:2,outdir:'root',jobs:Object.values(jobs)});
(async()=>{
  context.renderBatch(batch()); await tick();
  assert.equal(context.currentJobId,'a');
  assert.equal(context.logBox.textContent,'sample A log');
  jobs.a = payload('a','finished','sample A finished');
  jobs.b = payload('b','running','sample B log');
  context.renderBatch(batch()); await tick();
  assert.equal(context.currentJobId,'b');
  assert.equal(context.logBox.textContent,'sample B log');
  await element('batchJobList').children[0].children[0].onclick();
  assert.equal(context.followBatchJob,false);
  assert.equal(context.logBox.textContent,'sample A finished');
  context.renderBatch(batch()); await tick();
  assert.equal(context.currentJobId,'a');
  assert.equal(context.logBox.textContent,'sample A finished');
  context.followBatchJob=true;
  jobs.b=payload('b','finished','sample B finished');
  context.renderBatch({...batch(),status:'finished',completed:2}); await tick();
  assert.equal(context.logBox.textContent,'sample B finished');
  let release;
  context.fetch=()=>new Promise(resolve=>{release=resolve;});
  context.currentJobId='a';
  const stale=context.refreshJob({schedule:false});
  context.currentJobId='b';
  release({ok:true,json:async()=>jobs.a}); await stale;
  assert.equal(context.logBox.textContent,'sample B finished');
  assert.ok(calls.includes('/api/jobs/a') && calls.includes('/api/jobs/b'));
  new vm.Script(script);
  console.log('PASS: automatic batch logs, next sample, manual selection, final log, stale response protection, UI syntax');
})().catch(error=>{console.error(error);process.exitCode=1;});
