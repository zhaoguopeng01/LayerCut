// Logic check with a minimal DOM. Does not render a real browser.
const fs = require("node:fs")
const vm = require("node:vm")
const assert = require("node:assert/strict")
const html = fs.readFileSync(process.argv[2],"utf8")
const script = html.match(/<script>([\s\S]*?)<\/script>/)[1]
const nodes = new Map()
const document = {
  getElementById(key){
    if (!nodes.has(key)) nodes.set(key, {
      style:{},parentElement:{style:{}},getContext(){return {
        createImageData:(w,h)=>({data:new Uint8ClampedArray(w*h*4)}),putImageData(){}
      }},
      getBoundingClientRect(){return {width:this.width,height:this.height,left:0,top:0}},
      setPointerCapture(){}
    })
    return nodes.get(key)
  }
}
const scope = vm.createContext({document,atob,assert})
vm.runInContext(script, scope, {timeout:2000})
const result = vm.runInContext(`
  assert.equal(selection().zyx.length,0)
  assert.equal(id("save").disabled,true)
  const first = proposed.findIndex(x=>x===1)
  go(Math.floor(first/area)+rec.start)
  const evt={pointerId:7,currentTarget:dst,clientX:(first%width)+0.1,clientY:Math.floor((first%area)/width)+0.1,button:0}
  dst.onpointerdown(evt);dst.onpointerup(evt)
  assert.equal(selection().zyx.length,1)
  id("reset").onclick()
  assert.equal(selection().zyx.length,0)
  id("accept").onclick(); id("clear").onclick()
  assert.equal(selection().zyx.length,0)
  id("view").onclick();assert.equal(id("accept").disabled,true);id("view").onclick()
  for(let i=rec.start;i<=end;i++){go(i);id("accept").onclick()}
  assert.equal(id("save").disabled,false)
  assert.equal(selection().zyx.length,proposed.reduce((a,b)=>a+b,0))
  JSON.stringify(selection())
`,scope,{timeout:2000})
process.stdout.write(result)
