from model import *
import docx,glob
from docx.shared import Pt,Mm,RGBColor
from docx.oxml import OxmlElement as el
from docx.oxml.ns import qn
from docx.enum.table import WD_CELL_VERTICAL_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
d=docx.Document(glob.glob('../附件6*.docx')[0])
body=d._element.body
ps=d.paragraphs
for o in list(body):
 if o is ps[28]._p:break
for o in list(body)[list(body).index(ps[28]._p)+1:]:
 if not o.tag.endswith('sectPr'):body.remove(o)
nav='10334B';teal='006E72';slate='395366'
def style(r,n=12,bold=False,col='182D3A',font='宋体'):
 r.font.name='Times New Roman';r._element.get_or_add_rPr().rFonts.set(qn('w:eastAsia'),font)
 r.font.size=Pt(n);r.bold=bold;r.font.color.rgb=RGBColor.from_string(col);r.font.highlight_color=None
 return r
for j,s in {1:'2026年秋季学期',10:'独立 X 舵 AUV 设计（R7.5 中性浮力版）',11:'',18:'班级：_________',19:'组号：_________',20:'姓名：_________  _________  _________',21:'　　　_________  _________  _________',23:'2027 年 1 月 2 日'}.items():
 p=ps[j];p.clear();
 if j in [18,19,20,21]:
  p._p.remove(p._p.pPr);p.paragraph_format.left_indent=Mm(39);p.paragraph_format.line_spacing=Pt(28);p.alignment=0
 style(p.add_run(s),22 if j==10 else 14,j in (1,10),'000000')
sec=d.sections[-1]
def para(s='',n=12,bold=False,col='182D3A',align=0,bef=0,aft=5,lead=20,indent=False,face='宋体',p=None):
 p=d.add_paragraph() if p is None else p
 p.alignment=align
 q=p.paragraph_format;q.space_before=Pt(bef);q.space_after=Pt(aft);q.line_spacing=Pt(lead);q.first_line_indent=Pt(2*n if indent else 0)
 if s:style(p.add_run(s),n,bold,col,face)
 return p
def txt(s):return para(s,12,indent=True)
def sub(s):para(s,13,True,teal,0,7,4,21,False,'黑体')
def note(s):para(s,10.5,False,slate,0,4,4,16)
def eq(s):para(s,12,True,nav,1,2,6,19)
def fig(file,w,cap):
 p=para(align=1,lead=14,aft=0);p.paragraph_format.line_spacing=1.0
 p.add_run().add_picture(file+'.png',width=Mm(w));para(cap,10.5,False,slate,1,3,5,16)
def table(head,data,widths,n=10.5,ht=20):
 data=[head]+data
 t=d.add_table(rows=len(data),cols=len(head));t.autofit=False;t.alignment=1
 for c,w in zip(t.columns,widths):c.width=Mm(w)
 for i,row in enumerate(data):
  rr=t.rows[i];rr.height=Pt(ht)
  for j,v0 in enumerate(row):
   cell=t.cell(i,j);cell.width=Mm(widths[j]);cell.vertical_alignment=WD_CELL_VERTICAL_ALIGNMENT.CENTER
   sh=el('w:shd');sh.set(qn('w:fill'),nav if not i else ('E9F2F5' if i%2 else 'F6F9FA'));cell._tc.get_or_add_tcPr().append(sh)
   para(str(v0),n,i==0,'FFFFFF' if not i else nav,1 if j or not i else 0,1,1,n+4,p=cell.paragraphs[0])
def field(p,key):
 t=el('w:fldSimple');t.set(qn('w:instr'),key);p._p.append(t)
sec.header.is_linked_to_previous=False
sec.footer.is_linked_to_previous=False
para('哈尔滨工程大学  /  船舶工程学院                       海洋机器人设计课程设计',10,False,slate,p=sec.header.paragraphs[0])
ft=para('AUV 方案设计     /     ',10,False,slate,1,p=sec.footer.paragraphs[0]);field(ft,'PAGE')
num=el('w:pgNumType');num.set(qn('w:start'),'1');sec._sectPr.append(num)
ver='R7.5'



def page(i):
 p=para(str(i)+'  '+titles[i-1],18,True,nav,0,0,12,30,False,'黑体')
 p.paragraph_format.page_break_before=True
 op=el('w:outlineLvl');op.set(qn('w:val'),'0');p._p.get_or_add_pPr().append(op)
def read(s):
 with open(s+'.csv',encoding='utf-8-sig') as ff:return list(csv.reader(ff))[1:]
sc=scenario();pw=sc[8];runh=200/(speed*1.852)
app=appendages(speed);dr=drag(speed)
titles=['主要指标与版本比较','总布置与装配净距','耐压舱外压校核','母型换算与全艇阻力','巡航功率与推进器比选','电池选型与航程复算','质量、排水与配平','抗滚与航程裕量','分工与资料来源']
para('目  录',19,True,nav,1,0,20,30)
table(['章','内容','正文页'],[[i,t,i+1]for i,t in enumerate(titles,1)],[18,125,27],12,32)
sub('设计摘要')
txt('推荐昊野 TZ1060，选用 1500 m 版本。2.64 kn 全设备巡航时，计入持续抗滚和 5% 安装推力损失，主推预计输入 114.53 W，控制负载 155 W，静水航程 206.32 km。满载质量 251.52 kg，重心低于浮心 10.35 mm。')
txt('动力、控制两路均按标称能量的 81% 计算。若在安装损失基础上再加 0.38 kgf 读图偏差、控制负载提高至 158 W，估算航程仍有 202.40 km。')
page(1)
txt('保持任务速度、独立 X 舵、500 mm 直径和 943 mm 耐压舱。按巡航点所需输入功率选择主推，并以 4 kn 推力、1000 m 水深和 200 km 静水航程作为约束。')
table(['项目','R7.5','R7.5'],[['主推进器','TZ1050S','TZ1060'],['巡航速度 kn','2.64','2.64'],['主推输入（无安装损失）W','155.46','105.87'],['同计 5% 推力损失 W','163.64','114.53'],['动力电池','70S14P · 980 芯','70S12P · 840 芯'],['控制电池','8S122P · 976 芯','8S124P · 992 芯'],['电芯总质量 kg','88.998','83.356'],['艏 / 中 / 艉 mm','158 / 853 / 450','130 / 853 / 450'],['主艇长 / 含主推长 mm','1461 / 1817','1433 / 1828.9'],['满载质量与排水质量 kg','254.473','251.517'],['净配重 kg','0.653','2.767'],['重心低于浮心 mm','5.518','10.346'],['各版本报告航程 km','202.99','206.32']],[65,52,53],10,22)
sub('减重与配平')
txt('动力少 140 芯，控制增加 16 芯，合计减重 5.642 kg。电源与保护恢复到 6 kg，布线与安装恢复到 5 kg。艏段缩短 28 mm，推进器加长 39.9 mm，含主推总长增加 11.9 mm。')
txt('R7.5 原报告未扣安装推力损失。两艇分别按本艇阻力、相同的 5% 损失复算，新版巡航输入降低约 30.0%。两版航程均受独立电池分配影响，推进节电主要用于减少电芯。')
page(2)
fig('总布置',168,'图 1　纵剖与电池盘布置。站位 s = −X，向艉递增，单位 mm。')
table(['部件','站位 s / mm','布置与净距'],[['平行中体','130～983','艏艉段只容纳封头及推进相关结构'],['DVL / 声呐电子舱','200','舱外，中心 Z 分别为 157、−105'],['四台舵机','200','Y = ±110，Z = −60、120'],['侧扫换能器','478～978','左右各一块，外置于平行段'],['耐压舱','270～1213','两球心在 520、963，外径 500'],['电池 / 隔板','350～700 / 704～708','隔板两侧各留 4'],['主控 / 惯导','712～1112 / 718～868','Z 向相隔 10，惯导在上'],['电源双盒','783～923','位于主控两侧，横向净距 12.5'],['舵轴 / 主推','1305 / 1433～1828.9','舵后缘至主推 15.5']],[42,58,70],9.5,22)
sub('五盘装配')
txt('电芯直径 18.3 mm、高 65.2 mm。采用 18.9 mm 三角节距，壳间净距 0.6 mm，轴向节距 70 mm。前三盘为控制组，依次为 2、3、3 串，每串 124 并。后两盘各为 35 串 12 并，动力与控制分盘汇流。')
txt('五盘电芯最大外缘半径分别为 163.85、211.32、214.16、214.08、214.08 mm。首盘前缘球壳内半径 170.82 mm，盘架半径 167 mm。其余盘架最大半径 219 mm，穿过半径 222 mm 的内环时留 3 mm。')
page(3)
sub('材料与载荷')
txt('沿用 7075-T73 系铝合金方案，密度 2810 kg/m³，弹性模量 E = 71 GPa，泊松比 0.33，屈服强度按 350 MPa 估算。材料数据见 [5]，实际锻件需凭材证确认。')
eq('设计外压 p = 1.5 × 1025 × 9.81 × 1000 Pa = 15.083 MPa')
txt('圆筒名义厚度 18.4 mm，半球封头 9 mm，均扣除 1 mm 余量。外半径 R = 250 mm，内外半径比 λ = 1 − t/R，t 为有效厚度。按封闭厚壁壳内表面等效应力求屈服压力。')
eq('圆筒 Py = 350(1 − λ²)/√3　　 半球 Py = 350(1 − λ³)/1.5')
sub('圆筒失稳筛选')
txt('取消中环后，按 [6] 取等效跨度 443 + 500/3 = 609.67 mm。令 u = t/500，使用下式估算弹性临界压力，交互压力按 PyPe/(Py + Pe) 比较。')
eq('Pe = 2.42 E u²·⁵ / [(1 − 0.33²)⁰·⁷⁵ (609.67/500 − 0.45√u)]')
table(['名义厚 mm','有效厚 mm','屈服 MPa','弹性 MPa','交互 MPa'],[[f'{check(t)[i]:.2f}' for i in [0,1,3,4,5]]for t in [17,17.4,18,18.2]],[34]*5,10.5,23)
txt('18.4 mm 筒壁在设计压力下的等效应力为 194.44 MPa，交互压力 15.71 MPa，较设计压力高约 4.1%。半球屈服压力 21.69 MPa，按 [7] 取完整球壳弹性值 88.93 MPa，假定折减至 20% 后为 17.79 MPa。')
sub('封头与艉段')
txt('后球心至尾段起点只有 20 mm，肩部空间不足以铺设硬质蒙皮。自 s = 1033 mm 起采用 2 mm 玻璃钢替换等体积浮力材，起点径向余量约 2.62 mm。止口连续承压宽按 18 mm 估算，平均面压 108.65 MPa。')
note('以上仅为课程初算。失稳折减和交互式未按规范定级，1000 m 下的初始缺陷、开孔、密封槽、疲劳与整体稳定性仍需有限元分析和水压试验。')
page(4)
txt('按附件 5 的傅汝德换算法，设计艇与母型艇在相同弗劳德数下取相同剩余阻力系数。母型长 2.340 m，湿面积 1.7820 m²。设计艇主艇长 1.433 m，湿面积 2.1912 m²。两艇均按半椭球艏、圆柱中体和尾部型值分段积分。')
eq('Vm = V√(2.340/1.433)　　 Cf = 0.075 / (log₁₀ Re − 2)²')
eq('Cr = Cr,m = Rm / (½ρVm²Sm) − Cf,m　　 R裸 = ½ρV²S (Cf + Cr)')
txt('运动黏度取 1.307×10⁻⁶ m²/s。巡航对应母型 3.374 kn，在 3.0 与 3.5 kn 间线性插值得 Cr = 0.010538，设计艇 Cf = 0.004307。母型数据止于 5 kn，设计艇超过约 3.91 kn 后沿用末点 Cr，高速段存在外推不确定性。')
fig('阻力',152,'图 2　裸艇与含附体的零舵角阻力。附体单列，不改变母型 Cr。')
table(['航速 kn','裸艇 N','四舵 N','侧扫 N','槽座轴 N','合计 N'],[[n,*[f'{i:.2f}'for i in (drag(n)[4],*appendages(n)[3:5],sum(appendages(n)[5:8]),drag(n)[5])]]for n in [2,2.64,3,4,5]],[28,28,28,28,30,28],10,19)
note('四舵单片面积 0.0225 m²，厚弦比 0.12。侧扫迎流面积 2×46×32 mm²，阻力系数 1.05。双索槽系数 0.50，舵座迎流宽度由 30 减至 22 mm，舵座与短轴取局部流速 0.85V。')
page(5)
sub('按任务推力比较')
txt('2.64 kn 对应 1.358 m/s。四片舵在 2 N·m 持续扰矩下各承担 1.923 N，按局部流速 0.85V、展弦比 1、效率因子 0.75 估算诱导增阻 0.409 N。安装推力损失 5% 为设计假设。')
eq('查图推力 = (37.383 + 0.409) / (0.95 × 9.80665) = 4.056 kgf')
table(['候选主推','画册 PDF 页','巡航输入估计','取舍依据'],[['T550S','43','约 250～300 W','3 kn 代读，低速功率偏高'],['TZ1050','44','约 200～300 W','3 kn 代读，无 2 kn 曲线'],['TZ1050S','45','约 162 W','原方案，沿用 3 kn 代读'],['T1020','32','约 150～250 W','按 2、3 kn 曲线粗读'],['TZ1080','34','约 200～350 W','按 2、3 kn 曲线粗读'],['TZ1060','33','约 115 W','有 2～4 kn 正推力曲线']],[35,30,43,62],9.5,22)
note('同一 R7.5 艇体、同一查图推力。区间为曲线粗读范围，未作台架验证。TZ1050S 在原艇体上需 163.64 W。候选排序受低功率区分辨率及来流条件影响。')
sub('TZ1060 查图复算')
table(['输入 W',*kw[:8]],[[name,*vals[:8]]for name,vals in [('2 kn / kgf',t2),('3 kn / kgf',t3),('4 kn / kgf',t4)]],[34]+[17]*8,9.5,19)
txt('按附件 3 印刷页 67 图 2 估读。2.64 kn 时，在 2、3 kn 间插值，100 W 与 150 W 对应 3.716、4.888 kgf。再按所需推力反插，低于 100 W 的工况统一按 100 W 预算。')
eq('P = 100 + 50 × (4.0565 − 3.716) / (4.888 − 3.716) ≈ 114.53 W')
txt('4 kn 需要 83.78 N，折算为 8.99 kgf，约需 492 W。600 W 档约 10.5 kgf，可覆盖需求。4 kn 为有图可核的最高速度，未外推物理极限。')
note('选 0～1500 m、260 V DC 供电方案，信号电源 12 V，额定功率 2.3 kW、额定转速 1880 r/min。外径 235 mm、长 395.9 mm，空中与水中质量取 7.5、5.1 kg。驱动与电压档位须订货确认。')
page(6)
sub('双路电池匹配')
txt('按附件 4 采用 ICR18650，单芯 3.7 V、2.2 Ah、45.5 g。两路均按放电比例 90% 与平均变换效率 90% 计算，得到负载端能量 81%，不再另扣电损。主推经升降压稳至 260 V，控制输出 24 V 和 12 V。')
table(['参数','动力组','控制组'],[['串并联','70S12P','8S124P'],['标称电压 / 容量','259 V / 26.4 Ah','29.6 V / 272.8 Ah'],['设计电压范围 V','210～294','24～33.6'],['标称能量 Wh',f'{ep:.2f}',f'{ec:.2f}'],['可用能量 Wh',f'{ep*.81:.2f}',f'{ec*.81:.2f}'],['200 km 需求 Wh',f'{pw*runh:.2f}',f'{155*runh:.2f}'],['持续供电 h',f'{ep*.81/pw:.2f}',f'{ec*.81/155:.2f}']],[56,57,57],10,19)
txt('侧扫声呐、DVL、主控及惯导分别为 60、10、40、20 W，辅助设备和舵控另计 15、10 W。按 2300 W 峰值、最低组压 210 V 和 90% 转换效率，单颗动力芯约 1.014 A，低于手册标准放电电流 1.1 A。温升和保护动作待测。')
eq('D = 1.852 n × min(0.81 E动 / P推，0.81 E控 / 155)')
fig('航程',155,'图 3　含持续抗滚和安装推力损失的静水航程。深蓝线取两路较小值。')
txt('2.64 kn 航行 200 km 需 40.91 h。控制组先耗尽，静水航程 206.32 km。若电池保持 R7.5 配置，换桨后控制组仍将航程限制在 202.99 km。')
page(7)
txt('以艏端为原点，X 向艏为正，Z 向下为正。左右对称，Y 坐标取零。下表净增项已扣除被替换材料。压载采用铅替换 LD1000 浮力材。')
table(['部件','质量 kg','X / mm','Z / mm'],[[t,f'{m:.3f}',f'{-1000*x:.2f}',f'{1000*z:.2f}']for t,m,x,z in rows],[70,34,34,32],9.5,15.5)
txt(f'主艇体体积 {V*1000:.3f} L，扣除耐压舱、DVL 与声呐电子舱后，浮力材按 390 kg/m³ 计。计入换能器、主推、舵翼、支座及索槽，总排水体积 {disp/rho*1000:.3f} L。')
eq(f'Σm = ρΣV = {disp:.3f} kg　　 XG = ΣmX/Σm = XB = ΣVX/ΣV = {-1000*G:.3f} mm')
txt(f'重心 ZG = {ZG*1000:.3f} mm，浮心 ZB = {Z*1000:.3f} mm。重心低于浮心 {(ZG-Z)*1000:.3f} mm。设计密度下净浮力为零，未计吸水、受压变形和海水密度变化，失电后不能保证自行上浮。')
page(8)
sub('配重与横滚')
txt('五盘电芯中心相对盘心向下偏移 0、11、14、5、5 mm。前、后配重中心分别为 s = 68、1228 mm，Z = 175、145 mm。铅按 11340 kg/m³ 替换浮力材，需约 13.9 和 238.8 cm³，预留 40 × 18 × 20 和 70 × 114 × 30 mm 空间。')
eq('恢复力矩 = mg BG sinφ ≈ 25.52 sinφ N·m')
txt('按四片舵平均分摊横滚力矩，力臂 0.26 m，局部流速 0.85V，升力斜率取 π/2 每弧度。表中主动舵角为保持水平所需的共同抗滚分量。')
table(['扰矩 N·m','纯被动横倾 °','主动舵角 °','推进输入 W'],[[r[0],*[f'{float(w):.2f}'for w in r[1:4]]] for r in read('抗滚')],[38,46,42,44],10,18)
note('2 N·m 是对比工况。实际桨轴反扭矩、滑流及舵效尚未实测，需要验证组合操舵时的剩余舵角和舵机功耗。')
sub('速度选择与不利工况')
txt('组合工况在 5% 安装损失基础上，查图推力增加 0.38 kgf、控制侧升至 158 W。2.64 kn 时主推需 130.74 W。按 200 km 需求向上取整，动力至少 12 并、控制至少 123 并，控制再留 1 并。')
table(['速度 kn','基准输入 W','基准航程 km','组合输入 W','组合航程 km'],[[n,*[f'{z:.2f}'for z in (*scenario(n)[8:],*scenario(n,err=.38,ctrl=158)[8:])]]for n in [2.61,2.64,2.66,2.68,2.74,4]],[28,35,36,35,36],9.5,18)
txt('按 0.01 kn 扫描，基准最长航程出现在 2.74 kn，但组合工况仅有 191.56 km。建议保留功率更低的 2.64 kn。逆流 0.1 kn 时基准对地航程约 198.50 km，组合工况再将扰矩提高至 4 N·m 时约 198.60 km。')
page(9)
sub('9.1  团队任务分工表')
note('以下为六人建议分工。由组长核对实际任务、完成质量和个人贡献后填写姓名、学号及推荐成绩。')
table(['序号','姓名','学号','角色','任务分工与复核内容','推荐成绩'],[[str(i+1),'','',('组长' if i==0 else '组员'),s,''] for i,s in enumerate(['协调接口、确定主尺度、汇总技术指标与报告','母型型线积分、阻力换算及曲线复核','耐压舱设计、强度与稳定性计算','四舵分配、抗滚与操纵性校核','电芯选型、成组布局与双电池航程','总布置、重浮力矩、供电与方案比较'])],[14,19,25,16,74,22],10.5,31)
sub('9.2  参考文献及数据来源')
for s in ['[1] 哈尔滨工程大学船舶工程学院. AUV 设计作业要求，2026-12-02. 图 1～5、表 1 及附件 1 母型艇 DWG、附件 2 尾部型值表。','[2] 课程资料. 航程及经济航速估算过程，2025-11-10，双电池组部分及式（3.126）、（3.132）～（3.134）. 另参照基于缩比模型阻力试验结果估算阻力，2024-11-28。','[3] 昊野科技. 水下推进系统产品画册，2025-03-24 版. PDF 第 32～34、42～45 页，重点采用印刷页 66～67 的 TZ1060 选型表及正向推力图 2。','[4] 752 厂. 二次锂电池选型手册. 第 5.3 节，圆柱形及方形容量型锂离子电池性能表。','[5] Gould Alloys. Aluminium Alloy QQ-A-250/12 T7351 Plate. 板材物性及力学性能表。','[6] TU Delft Repository. Power Plant, §6.3, p. 54, Eq. (6.19). Windenburg–Trilling 外压圆筒失稳公式。','[7] Audoly B, Hutchinson J W. Localization in Spherical Shell Buckling. 经典完整球壳外压屈曲及缺陷敏感性分析。']:
 para(s,11,False,nav,0,2,4,17)
for j,url in enumerate(['https://gouldalloys.com/resources/data-sheets/view/Gould-Alloys-Limited_Aluminium-Alloy-QQ-A-25012-T7351-Plate_224.pdf','https://repository.tudelft.nl/file/File_48125236-fd37-4472-a1f7-8c187ecfd7bd?preview=1#page=68','https://groups.seas.harvard.edu/hutchinson/papers/2019-4-LocalizationBucklingSpheres.pdf']):
 p=para('',10,lead=13,aft=2);link=el('w:hyperlink');link.set(qn('r:id'),p.part.relate_to(url,docx.opc.constants.RELATIONSHIP_TYPE.HYPERLINK,is_external=True));rr=style(p.add_run('['+str(5+j)+']  '+['材料物性数据表','圆筒计算公式原文','球壳失稳论文原文'][j]),10,False,teal);rr.underline=True;link.append(rr._r);p._p.append(link)
d.core_properties.author='';d.core_properties.title='独立 X 舵 AUV 设计（R7.5 中性浮力版）'
note('附体算法依据第三章《UMV 系统设计》3.2.7.3，PPT 第 140～142 页。TZ1060 曲线取点及组合偏差参照王佳晖 252.50 kg 方案 energy81.py（DesignAUV PR #12），以本艇阻力重算。')
d.core_properties.title=ver+' 独立 X 舵轻量化方案'
d.save('独立X舵-'+ver+'-方案设计报告.docx')

