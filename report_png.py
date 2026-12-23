"""Dark report raster layout, using measured text widths and dynamic row heights."""
import re
from i18n import translate
from caribe import display_source
from haplogrupos import haplogroup_line
from interface import DARK_REPORT, SIMILARITY_COLORS
from similaridade import similarity_items, TITLE

def render_png(result,path,language,show_references,report_sections,percent,reference_description):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_agg import RendererAgg
    from matplotlib.font_manager import FontProperties
    from matplotlib.patches import Rectangle
    from functools import lru_cache
    t=lambda text:translate(text,language)
    c=DARK_REPORT
    ink,muted=c['ink'],c['muted']
    band_font=17; label_font=16; value_font=20; sim_font=14; detail_font=12
    band_step=.31; label_step=.30; sim_step=.25; detail_step=.23
    measure=RendererAgg(72,72,72)
    @lru_cache(maxsize=2048)
    def width(text,size,weight):
        return measure.get_text_width_height_descent(text,FontProperties(size=size,weight=weight),ismath=False)[0]/72
    def wrap(runs,max_width,size,weight):
        # Non-breaking short colored runs remain together; measure in inches.
        lines=[[]];w=0.
        for text,color in runs:
            for word in re.findall(r'[^ \t\n]+[ \t]*|[ \t\n]+',text):
                for part in split_word(word,max_width,size,weight):
                    v=width(part,size,weight)
                    if lines[-1] and w+v>max_width:
                        lines.append([]);w=0.
                        part=part.lstrip();v=width(part,size,weight)
                    if part:
                        if lines[-1] and lines[-1][-1][1]==color:
                            prev=lines[-1].pop()[0]
                            lines[-1].append((prev+part,color))
                        else:lines[-1].append((part,color))
                        w+=v
        return lines
    def split_word(word,limit,size,weight):
        if width(word,size,weight)<=limit:return [word]
        out=[];part=''
        for ch in word:
            if part and width(part+ch,size,weight)>limit:
                out.append(part);part=''
            part+=ch
        if part:out.append(part)
        return out
    def draw(lines,x,y,size,weight,step):
        for line in lines:
            at=x
            for text,color in line:
                ax.text(at,y,text,fontsize=size,weight=weight,color=color,va='top',parse_math=False)
                at+=width(text,size,weight)
            y+=step

    title=wrap([(result['name'],ink)],9.1,23,'bold')
    brand_width=width(' — yAdmixture',23,'bold')
    if sum(width(part,23,'bold') for part,_ in title[-1])+brand_width>9.1:
        title.append([('— ',ink),('yAdmixture',c['brand'])])
    else:
        title[-1].extend([(' — ',ink),('yAdmixture',c['brand'])])
    haplo=wrap([(haplogroup_line(result,language),ink)],9.1,13.5,'bold')
    title_step=.41;haplo_step=.29
    top=.36
    haplo_y=top+len(title)*title_step+.19
    start=haplo_y+len(haplo)*haplo_step+.28
    entries=[]
    for section,color,rows,total in report_sections(result):
        band_label=wrap([(t(section),'white')],7.55,band_font,'bold')
        bh=max(.60,band_step*len(band_label)+.25)
        entries.append(('band',bh,color,total,band_label))
        for row in rows:
            label=wrap([(t(display_source(row)),ink)],7.0,label_font,'bold')
            items=similarity_items(result,row)
            sim=None
            sim_height=0.
            if items:
                heading=wrap([('✦ '+t(TITLE)+':',muted)],8.42,sim_font,'normal')
                candidates=[(SIMILARITY_COLORS[tier],wrap([(t(name),SIMILARITY_COLORS[tier])],8.05,sim_font,'normal'))
                            for name,tier in items]
                sim=(heading,candidates)
                sim_height=.035+sim_step*len(heading)+.025+sum(sim_step*len(lines)+.008 for _,lines in candidates)
            desc=wrap([(reference_description(row,result,language=language),muted)],8.6,detail_font,'normal') if show_references else []
            rh=.23+label_step*len(label)+sim_height+(.06+detail_step*len(desc) if desc else 0)
            entries.append(('row',rh,color,row['percent'],(label,sim,desc)))
    notes=[]
    for item in result.get('unavailable_references',[]):
        notes+=wrap([(t(item['label'])+': '+t(item['reason']),muted)],9.1,detail_font,'normal')
    height=start+sum(x[1] for x in entries)+(.22+detail_step*len(notes) if notes else .12)
    fig=plt.figure(figsize=(10,height),facecolor=c['background'])
    ax=fig.add_axes([0,0,1,1]);ax.set_xlim(0,10);ax.set_ylim(height,0);ax.axis('off')
    draw(title,.45,top,23,'bold',title_step)
    draw(haplo,.45,haplo_y,13.5,'bold',haplo_step)
    y=start
    for kind,h,color,val,data in entries:
        if kind=='band':
            ax.add_patch(Rectangle((0,y),10,h,color=color))
            draw(data,.45,y+(h-band_step*len(data))/2,band_font,'bold',band_step)
            ax.text(9.55,y+h/2,percent(val,language),fontsize=value_font,weight='bold',color='white',va='center',ha='right',parse_math=False)
        else:
            label,sim,desc=data
            ax.scatter([.57],[y+.25],s=78,color=color,edgecolors='#ffffff50',linewidths=.6)
            draw(label,.9,y+.11,label_font,'bold',label_step)
            ax.text(9.55,y+.09,percent(val,language),fontsize=value_font,weight='bold',color=ink,va='top',ha='right',parse_math=False)
            cursor=y+.11+label_step*len(label)
            if sim:
                heading,candidates=sim
                cursor+=.035
                draw(heading,1.05,cursor,sim_font,'normal',sim_step)
                cursor+=sim_step*len(heading)+.025
                for bullet_color,lines in candidates:
                    ax.text(1.25,cursor,'•',fontsize=sim_font,color=bullet_color,va='top',parse_math=False)
                    draw(lines,1.48,cursor,sim_font,'normal',sim_step)
                    cursor+=sim_step*len(lines)+.008
            if desc:
                cursor+=.06
                draw(desc,.9,cursor,detail_font,'normal',detail_step)
            ax.plot([.9,9.55],[y+h-.03,y+h-.03],color=c['edge'],lw=.8)
        y+=h
    if notes:draw(notes,.45,y+.10,detail_font,'normal',detail_step)
    fig.savefig(path,dpi=180,facecolor=c['background']);plt.close(fig)
