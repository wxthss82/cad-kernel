// Renders each caption of a captions file (start \t end \t text) to a PNG:
// a dark translucent band with white text, or a larger title card for text
// starting with '#'. Usage: swift captions.swift captions.tsv outdir width
import AppKit

let args = CommandLine.arguments
let lines = try! String(contentsOfFile: args[1], encoding: .utf8).split(separator: "\n")
let outdir = args[2]
let width = Int(args[3])!
for (k, line) in lines.enumerated() {
    let parts = line.split(separator: "\t", maxSplits: 2).map(String.init)
    var text = parts.count > 2 ? parts[2] : ""
    let title = text.hasPrefix("#")
    if title { text.removeFirst() }
    let font = NSFont.systemFont(ofSize: title ? 40 : 28, weight: title ? .semibold : .medium)
    let style = NSMutableParagraphStyle()
    style.alignment = .center
    let attributes: [NSAttributedString.Key: Any] = [.font: font, .foregroundColor: NSColor.white, .paragraphStyle: style]
    // Long text wraps onto more lines; the band grows to hold them.
    let room = CGFloat(width) - 100
    let measured = (text as NSString).boundingRect(with: NSSize(width: room, height: 1000),
                                                   options: [.usesLineFragmentOrigin], attributes: attributes)
    let textHeight = ceil(measured.height)
    let height = Int(textHeight) + (title ? 84 : 44)
    let rep = NSBitmapImageRep(bitmapDataPlanes: nil, pixelsWide: width, pixelsHigh: height, bitsPerSample: 8,
                               samplesPerPixel: 4, hasAlpha: true, isPlanar: false, colorSpaceName: .deviceRGB,
                               bytesPerRow: 0, bitsPerPixel: 0)!
    NSGraphicsContext.saveGraphicsState()
    NSGraphicsContext.current = NSGraphicsContext(bitmapImageRep: rep)
    let bandWidth = min(CGFloat(width) - 40, ceil(measured.width) + 60)
    let band = NSRect(x: (CGFloat(width) - bandWidth) / 2, y: 8, width: bandWidth, height: CGFloat(height) - 16)
    NSColor(white: 0.08, alpha: title ? 0.78 : 0.62).setFill()
    NSBezierPath(roundedRect: band, xRadius: 14, yRadius: 14).fill()
    let textRect = NSRect(x: band.minX + 30, y: band.midY - textHeight / 2, width: band.width - 60, height: textHeight)
    (text as NSString).draw(with: textRect, options: [.usesLineFragmentOrigin], attributes: attributes)
    NSGraphicsContext.restoreGraphicsState()
    let png = rep.representation(using: .png, properties: [:])!
    try! png.write(to: URL(fileURLWithPath: "\(outdir)/caption_\(String(format: "%03d", k)).png"))
}
