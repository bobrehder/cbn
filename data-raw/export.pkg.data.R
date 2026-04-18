library (devtools)

source ("R/plib.R")
source ("R/cgm.R")
source ("R/cgm.xy.R")
source ("R/cgm.um.R")
source ("R/chain.models.R")
source ("R/dynamic.cgms.R")
source ("R/mrf.R")
source ("R/uncertain.cgm.R")
source ("R/ms.R")

external.data.defs = c (
  'cgm.p.range','min.cgm.p',
  'j.cgm.c1e1',
  'j.cgm.c1e2','q.cgm.c1e2',
  'j.cgm.c2e1','q.cgm.c2e1',
  'j.cgm.ch3','q.cgm.ch3',
  'j.cgm.c1e3','q.cgm.c1e3',
  'j.cgm.ic3e1','q.cgm.ic3e1',
  'j.cgm.ic2en1',
  'j.cgm.ch4','q.cgm.ch4',
  'j.cgm.ch3i1','q.cgm.ch3i1',
  'j.cgm.diamond','q.cgm.diamond',
  'j.cgm.extended.diamond','q.cgm.extended.diamond',
  'j.cgm.cc2.ac',
  'j.cgm.c1e4','q.cgm.c1e4',
  'j.cgm.ic4e1','q.cgm.ic4e1',
  'j.cgm.212','q.cgm.212',
  'j.cgm.311','q.cgm.311',
  'j.cgm.122','q.cgm.122',
  'j.cgm.221','q.cgm.221',
  'j.cgm.student','query.cgm.student',
  'j.cgm.ic2.cc2.shared.cause',
  'j.cgm.ch5','q.cgm.ch5',
  'j.cgm.ch3.i2','q.cgm.ch3.i2',
  'j.cgm.c2e3',
  'j.cgm.c2e1.c2e1',
  'j.cgm.cc2.ac2.e',
  'j.cgm.c1e4en','joint.cgm.c1e4en',
  'j.cgm.2211',
  'j.cgm.c1e5en','q.cgm.c1e5en',
  'j.cgm.1222',
  'j.cgm.c1e2.xy','q.cgm.c1e5en',
  'j.cgm.ch3.xy','q.cgm.ch3.xy',
  'j.cgm.ch3.xyz','q.cgm.ch3.xyz',
  'j.cgm.c2e1.xy','q.cgm.ic2e1.xy',
  'q.cgm.cc2e1.xy',
  'q.cgm.xc2e1.xy',
  'j.cgm.c1e2.um','j.cgm.ic2e1.um','j.cgm.cc2e1.um','j.cgm.c1e3.um','j.cgm.ic3e1.um',
  'j.cgm.ch3.um','j.cgm.ch4.um','j.cgm.212.um','j.cgm.311.um','j.cgm.113.um',
  'j.cm.ce..xc','j.cm.xe.ye..xy','j.cm.ce..xe','j.cm.cx.cy..xy',
  'j.cm.ex..xy.yz.xz','q.cm.ex..xy.yz.xz','j.cm.ac.bd..cd','q.cm.ac.bd..cd',
  'j.cm.ae.be..ex','j.cm.ze..xy.yz.xz','j.cm.ax.by.xe.ye..xy','j.cm.ax.by..xy.yz',
  'j.cm.ex..wx.xy.yz.xz','j.cm.eu.ew..uv.wx.xy.yz.xz','j.cm.cyc2.cyc3',
  'unfold.in.parallel',
  'j.cgm.cyc2','q.cgm.cyc2',
  'j.cgm.cyc3','q.cgm.cyc3',
  'j.cgm.ext.cyc3','q.cgm.ext.cyc3',
  'j.cgm.ext.cyc3.irrel','q.cgm.ext.cyc3.irrel',
  'j.cgm.abcd','q.cgm.abcd',
  'j.cgm.cyc2.c1e1','q.cgm.cyc2.c1e1',
  'j.cgm.cyc2.ch3','q.cgm.cyc2.ch3',
  'j.cgm.cyc2.cyc3','q.cgm.cyc2.cyc3',
  'j.mrf.xy','j.mrf.xyz','j.mrf.exz.xyz','j.mrf.wx.xy.yz.zw','j.mrf.cx.cy.cz',
   'cgm.sample.size','use.uncertain.cgm.hash',
  'ms.beta.default',
  'joint.c1e1.neighbors','joint.c1e2.neighbors','joint.c1e2.xy.neighbors','joint.ch3.xy.neighbors','joint.ic2e1.neighbors',
  'joint.ic2e1.xy.neighbors','joint.c2e1.xy.neighbors','joint.ch3.neighbors','joint.c1e3.neighbors','joint.ch4.neighbors',
  'joint.122.neighbors','joint.221.neighbors','joint.212.neighbors','joint.311.neighbors','joint.ch3.i2.neighbors','joint.113.neighbors',
  'joint.student.neighbors','joint.ic2e1.cc2e1.neighbors','joint.ic2e1.ic2e1.neighbors','joint.cc2e1.cc2e1.neighbors',
  'ms.transitions.in.parallel','ms.sample.in.parallel',
  'root.cause.p',
  'max.causal.str', 'min.alt.str',
  'prob.causal.str', 'prob.alt.str',
  'dcgm.chain3',
  'pcgm.chain3',
  'dcgm.chain3.inh.inh',
  'pcgm.chain3.inh.inh',
  'dcgm.collider.ic2',
  'pcgm.collider.ic2',
  'dcgm.collider.cc2',
  'pcgm.collider.cc2',
  'dcgm.chain4',
  'pcgm.chain4',
  'dcgm.chain4.bypass',
  'pcgm.chain4.bypass',
  'dcgm.collider.ic3',
  'pcgm.collider.ic3',
  'dcgm.collider.cc3',
  'pcgm.collider.cc3',
  'dcgm.unbal.collider',
  'pcgm.unbal.collider',
  'dcgm.diamond',
  'pcgm.diamond',
  'dcgm.extended.diamond',
  'pcgm.extended.diamond',
  'dcgm.unbal.tomato',
  'pcgm.unbal.tomato'
)

lapply (external.data.defs, \(di1) {
  eval (parse (text=paste ('use_data (', di1, ', overwrite=T)')))
})





