"""Trace the supplied archival chalk letters as one portable type glyph.

Usage: python draw.py [--source page_image.png|archive.pdf] [--out directory].
No anchor curve is hand-designed. The two broad polygon gates select regions
of the photograph; level sets of measured chalk contrast supply every outline.
"""
import argparse
import hashlib
import json
from pathlib import Path

import contourpy
from fontTools.fontBuilder import FontBuilder
from fontTools.feaLib.builder import addOpenTypeFeaturesFromString
from fontTools.pens.ttGlyphPen import TTGlyphPen
import numpy as np
from PIL import Image, ImageDraw, ImageFont
from reportlab.pdfgen.canvas import Canvas
import pypdfium2 as pdfium
from scipy import ndimage

HERE=Path(__file__).resolve().parent
BOX=(922,301,1218,513)
BASELINE=493
UNITS=4
UPM=1000
CODEPOINT=0xE000
# These loose gates exclude the ellipse, exponent n, subscript a and hand.
# They do not define either letter outline. Coordinates refer to the original image.
GATES=[
    [(922,490),(935,474),(965,458),(978,406),(1001,367),(1024,338),
     (990,337),(954,351),(928,363),(924,350),(953,321),(989,304),
     (1013,301),(1061,301),(1083,314),(1083,365),(1063,390),(1045,395),
     (1036,412),(1001,458),(1053,458),(1078,450),(1080,460),(1070,480),
     (1054,493),(981,484),(960,507),(935,512),(922,512)],
    [(1047,405),(1093,398),(1097,410),(1083,415),(1099,457),(1102,460),
     (1123,421),(1147,373),(1167,330),(1166,323),(1140,326),(1140,318),
     (1174,307),(1192,305),(1217,301),(1217,311),(1197,320),(1184,343),
     (1151,396),(1115,468),(1101,498),(1089,500),(1080,469),(1064,422),(1047,418)],
]


def digest(data):
    return hashlib.sha256(data).hexdigest()


def source_crop(source):
    if source is None:
        if (HERE/"source-crop.png").exists():
            return Image.open(HERE/"source-crop.png").convert("L"),"lossless reference crop"
        raise ValueError("Pass --source with the archived 1536 x 1024 illustration or companion PDF.")
    if source.suffix.lower()==".pdf":
        from pypdf import PdfReader
        for page in reversed(PdfReader(source).pages):
            for obj in page.images:
                im=obj.image
                if im and im.size==(1536,1024):
                    crop=im.convert("L").crop(BOX)
                    # The image and the archived crop are checked by canonical pixel digest below.
                    if digest(crop.tobytes())==CROP_DIGEST:
                        return crop,"archived PDF image"
        raise ValueError("Expected source illustration missing from PDF.")
    im=Image.open(source).convert("L")
    if im.size==(1536,1024): return im.crop(BOX),"reference illustration"
    if im.size==(BOX[2]-BOX[0],BOX[3]-BOX[1]): return im,"supplied reference crop"
    raise ValueError("The source must have its native dimensions.")


def gate_map(size):
    layers=[]
    for polygon in GATES:
        region=Image.new("1",size)
        ImageDraw.Draw(region).polygon([(x-BOX[0],y-BOX[1]) for x,y in polygon],fill=1)
        layers.append(np.asarray(region))
    return layers


def masks(crop):
    lum=np.asarray(crop,dtype=float)
    bg=ndimage.percentile_filter(lum,percentile=18,size=19,mode="reflect")
    ink=np.clip((lum-bg)/np.maximum(255-bg,1),0,1)
    level=ndimage.gaussian_filter(ink,.72)
    extracted=[]
    masks=[]
    for gate in gate_map(crop.size):
        raw=(level>.19)&gate
        raw=ndimage.binary_closing(raw,structure=np.ones((3,3),bool))
        labels,count=ndimage.label(raw,structure=np.ones((3,3),bool))
        sizes=np.bincount(labels.ravel());sizes[0]=0
        main=labels==np.argmax(sizes)
        # Include small fragmented tips only when they lie near the principal mark.
        distance=ndimage.distance_transform_edt(~main)
        for i in range(1,count+1):
            piece=labels==i
            if sizes[i]>=3 and np.min(distance[piece])<3.2: main|=piece
        # Fill chalk-grain voids; a true flourish counter exceeds the area cut.
        holes,num=ndimage.label(ndimage.binary_fill_holes(main)&~main)
        for i in range(1,num+1):
            part=holes==i
            if np.sum(part)<140: main|=part
        masks.append(main)
        extracted.append(np.where(gate & (ndimage.distance_transform_edt(~main)<2.2),ink,0))
    return masks,np.maximum.reduce(extracted),level


def area(x):
    return .5*np.sum(x[:,0]*np.roll(x[:,1],-1)-x[:,1]*np.roll(x[:,0],-1))


def inside(xy,p):
    x,y=xy; a=p; b=np.roll(p,-1,axis=0)
    hits=(a[:,1]>y)!=(b[:,1]>y)
    t=np.zeros(len(a));np.divide(y-a[:,1],b[:,1]-a[:,1],out=t,where=hits)
    return np.count_nonzero(hits & (x < a[:,0]+t*(b[:,0]-a[:,0])))%2


def curves(mask):
    signed=ndimage.distance_transform_edt(mask)-ndimage.distance_transform_edt(~mask)
    phi=ndimage.gaussian_filter(signed,.55)
    loops=[]
    for p in contourpy.contour_generator(z=phi).lines(0):
        if len(p)<7 or abs(area(p))<2.5: continue
        if np.linalg.norm(p[0]-p[-1])>1e-6: raise ValueError("Open outline touching crop boundary")
        length=np.r_[0,np.cumsum(np.linalg.norm(np.diff(p,axis=0),axis=1))]
        s=np.arange(max(8,round(length[-1]/1.35)))*length[-1]/max(8,round(length[-1]/1.35))
        points=np.stack([np.interp(s,length,p[:,i]) for i in (0,1)],axis=1)
        points=ndimage.gaussian_filter1d(points,.52,axis=0,mode="wrap")
        # All products share quantized native font outlines: 0.25 photo pixel units.
        points=np.round((points+.5)*UNITS)/UNITS
        loops.append(points)
    loops.sort(key=lambda a:abs(area(a)),reverse=True)
    for i,p in enumerate(loops):
        depth=sum(inside(p[0],other) for other in loops[:i])
        if (area(p)>0)!=(depth%2==0):loops[i]=p[::-1]
    return loops


def segments(p):
    for i,ctrl in enumerate(p):
        yield ctrl,(ctrl+p[(i+1)%len(p)])/2


def write_vectors(paths,out,size):
    width,height=size
    commands=[]
    can=Canvas(str(out/"lv.pdf"),pagesize=(width,height),invariant=1)
    can.setTitle("LV operator from the source chalk illustration")
    path=can.beginPath()
    for p in paths:
        start=(p[-1]+p[0])/2
        commands.append(f"M{start[0]:.3f},{start[1]:.3f}")
        path.moveTo(start[0],height-start[1])
        prev=start
        for c,end in segments(p):
            commands.append(f"Q{c[0]:.3f},{c[1]:.3f} {end[0]:.3f},{end[1]:.3f}")
            a=prev+2*(c-prev)/3; b=end+2*(c-end)/3
            path.curveTo(a[0],height-a[1],b[0],height-b[1],end[0],height-end[1]);prev=end
        path.close();commands.append("Z")
    can.drawPath(path,stroke=0,fill=1,fillMode=0);can.showPage();can.save()
    svg=(f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}">'
         '<title>LV operator traced from the archived chalk illustration</title>'
         '<path fill="currentColor" fill-rule="evenodd" d="'+" ".join(commands)+'"/></svg>\n')
    (out/"lv.svg").write_text(svg)


def write_font(paths,out,width):
    blank=TTGlyphPen(None).glyph()
    glyphs={".notdef":blank,"space":blank}
    def make(parts):
        pen=TTGlyphPen(None)
        for p in parts:
            pts=[(int(round(x*UNITS)),int(round((BASELINE-BOX[1]-y)*UNITS))) for x,y in p]
            pen.qCurveTo(*pts,None);pen.closePath()
        return pen.glyph()
    # If an application disables ligatures, the fallback characters still place
    # both traces in their measured relative positions. The V has a left overhang.
    split=135
    glyphs["L"]=make(paths[0])
    glyphs["V"]=make([p-np.array([split,0]) for p in paths[1]])
    glyphs["uniE000"]=make(paths[0]+paths[1])
    font=FontBuilder(UPM,isTTF=True)
    font.setupGlyphOrder(list(glyphs))
    font.setupCharacterMap({32:"space",76:"L",86:"V",0x2112:"L",0x1D4B1:"V",CODEPOINT:"uniE000"})
    font.setupGlyf(glyphs)
    advances={".notdef":500,"space":240,"L":split*UNITS,"V":(width-split)*UNITS,"uniE000":width*UNITS}
    font.setupHorizontalMetrics({name:(adv,getattr(glyphs[name],"xMin",0)) for name,adv in advances.items()})
    font.setupHorizontalHeader(ascent=815,descent=-185)
    font.setupNameTable({"familyName":"LV Manuscript","styleName":"Regular","fullName":"LV Manuscript Regular",
                         "psName":"LV-Manuscript","uniqueFontIdentifier":"LV-Manuscript-Chalk-1.1"})
    font.setupOS2(sTypoAscender=815,sTypoDescender=-185,sTypoLineGap=0,usWinAscent=815,usWinDescent=185,
                  sCapHeight=750,sxHeight=480)
    font.setupPost();font.setupMaxp()
    font.font["head"].created=font.font["head"].modified=2082844800+1700000000
    addOpenTypeFeaturesFromString(font.font,"feature liga { sub L V by uniE000; } liga;")
    font.save(out/"LV-Manuscript.ttf")


def render_font(path,size,k=4):
    w,h=size
    image=Image.new("L",(w*k,h*k))
    font=ImageFont.truetype(str(path),round(UPM*k/UNITS))
    ImageDraw.Draw(image).text((0,(BASELINE-BOX[1])*k),chr(CODEPOINT),anchor="ls",font=font,fill=255)
    return image.resize(size,Image.Resampling.LANCZOS)


def main(source,out):
    out.mkdir(parents=True,exist_ok=True)
    crop,origin=source_crop(source)
    if digest(crop.tobytes())!=CROP_DIGEST:raise ValueError("Reference pixel checksum differs")
    crop.save(out/"source-crop.png")
    two,alpha,contrast=masks(crop)
    paths=[curves(part) for part in two]
    write_vectors(sum(paths,[]),out,crop.size)
    write_font(paths,out,crop.width)
    glyph=render_font(out/"LV-Manuscript.ttf",crop.size)
    gm=np.asarray(glyph)>127
    fac=Image.new("RGBA",crop.size,(0,0,0,0));fac.putalpha(Image.fromarray((255*alpha).astype("uint8")))
    fac.save(out/"lv-facsimile.png")
    large=Image.new("RGBA",(crop.width*2,crop.height*2),(0,0,0,0))
    font=ImageFont.truetype(str(out/"LV-Manuscript.ttf"),UPM//2)
    ImageDraw.Draw(large).text((0,2*(BASELINE-BOX[1])),chr(CODEPOINT),anchor="ls",font=font,fill=(0,0,0,255))
    large.save(out/"lv.png")
    base=np.maximum.reduce(two)
    def boundary(b):return b&~ndimage.binary_erosion(b)
    distances=np.r_[ndimage.distance_transform_edt(~boundary(base))[boundary(gm)],
                    ndimage.distance_transform_edt(~boundary(gm))[boundary(base)]]
    support=np.logical_or.reduce(gate_map(crop.size))
    evidence=(contrast>.27)&support
    meaningful=evidence & (ndimage.distance_transform_edt(~base)<=3.2)
    result={"source_crop_native_coordinates":list(BOX),"grayscale_pixel_sha256":CROP_DIGEST,
            "glyph":"U+E000, LV or the script-letter pair ℒ𝒱","normalized_cap_baseline_source_y":BASELINE,
            "units_per_em":UPM,"glyph_width_em":crop.width*UNITS/UPM,
            "contours_per_letter":list(map(len,paths)),"native_silhouette_iou":int((gm&base).sum())/int((gm|base).sum()),
            "native_boundary_distance_px_median":float(np.median(distances)),
            "native_boundary_distance_px_95th":float(np.quantile(distances,.95)),
            "all_high_contrast_pixels_in_selection_gates_captured":float((gm&evidence).sum()/evidence.sum()),
            "local_high_contrast_chalk_support_in_outline":float((gm&meaningful).sum()/meaningful.sum()),
            "interletter_min_center_distance_px":float(ndimage.distance_transform_edt(~two[0])[two[1]].min()),
            "mask_pixel_bounds":[[int(x.min()+BOX[0]),int(y.min()+BOX[1]),int(x.max()+BOX[0]),int(y.max()+BOX[1])]
                                 for y,x in map(np.nonzero,two)]}
    doc=pdfium.PdfDocument(str(out/"lv.pdf"))
    pdf_image=doc[0].render(scale=4).to_pil().convert("L").resize(crop.size,Image.Resampling.LANCZOS)
    pdf_mask=np.asarray(pdf_image)<128
    result["vector_pdf_to_native_silhouette_iou"]=float((pdf_mask&base).sum()/(pdf_mask|base).sum())
    typedfont=ImageFont.truetype(str(out/"LV-Manuscript.ttf"),UPM)
    ordinary=Image.new("L",(crop.width*4,crop.height*4))
    ImageDraw.Draw(ordinary).text((0,4*(BASELINE-BOX[1])),"LV",anchor="ls",font=typedfont,fill=255)
    ordinary=np.asarray(ordinary.resize(crop.size,Image.Resampling.LANCZOS))>127
    result["typed_LV_to_single_glyph_iou"]=float((ordinary&gm).sum()/(ordinary|gm).sum())
    portable=Image.new("L",(crop.width*4,crop.height*4))
    ImageDraw.Draw(portable).text((0,4*(BASELINE-BOX[1])),"ℒ𝒱",anchor="ls",font=typedfont,fill=255)
    portable=np.asarray(portable.resize(crop.size,Image.Resampling.LANCZOS))>127
    result["unicode_pair_to_single_glyph_iou"]=float((portable&gm).sum()/(portable|gm).sum())
    assert result["unicode_pair_to_single_glyph_iou"]>.985
    (out/"LV.txt").write_bytes(chr(CODEPOINT).encode("utf-8"))
    assert result["native_silhouette_iou"]>.985
    assert result["vector_pdf_to_native_silhouette_iou"]>.985
    assert result["typed_LV_to_single_glyph_iou"]>.985
    assert result["all_high_contrast_pixels_in_selection_gates_captured"]>.985
    (out/"verification.json").write_text(json.dumps(result,indent=2)+"\n")
    specimen=Image.new("RGB",(3*(crop.width+12),crop.height+48),"white")
    native=crop.convert("RGB")
    overlay=np.zeros((crop.height,crop.width,3),np.uint8)
    overlay[:]=np.asarray(native)
    border=boundary(gm)
    overlay[border]=[237,144,60]
    solid=Image.new("RGB",crop.size,"white");solid.paste("black",(0,0,*crop.size),glyph)
    for j,(im,txt) in enumerate([(native,"Archival crop"),(Image.fromarray(overlay),"Vector edge on the same pixels"),(solid,"One-color type outline")]):
        xp=j*(crop.width+12)+6
        specimen.paste(im,(xp,26));ImageDraw.Draw(specimen).text((xp,7),txt,fill="#19272c")
    specimen.save(out/"comparison.png")
    # A second specimen displays the actual font rasterizer at ordinary body sizes.
    small=Image.new("RGB",(560,135),"white")
    draw=ImageDraw.Draw(small)
    draw.text((10,8),"LV Manuscript   |   glyph at actual raster sizes",fill="#253646")
    x=11
    for px in (13,18,26,36,58):
        f=ImageFont.truetype(str(out/"LV-Manuscript.ttf"),px)
        draw.text((x,87),chr(CODEPOINT),font=f,fill="black",anchor="ls")
        draw.text((x,106),str(px)+" px",fill="#465564")
        x+=75+int(px*.36)
    small.save(out/"inline-sizes.png")
    print(json.dumps(result,indent=2))


CROP_DIGEST="5ffac576d0c09205950d13fb6a2efffc09ec95ba201dca18d04e1a4a1b5036ee"
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path)
    p.add_argument("--out",type=Path,default=HERE)
    a=p.parse_args();main(a.source,a.out)
