// "Download results": the analyzed data as one .h5ad file and the run report (HTML), made by
// the server from the current analysis. Shown in Explore Results and in the Run record panel.
import { ChevronDown, Download, FileArchive, FileText } from "lucide-react";
import { useState } from "react";

import { serverDownloadUrl } from "../lib/serverDownload";
import { cn } from "../lib/utils";
import type { ExportInfo } from "../types";

export function ExportButtons({ info }: { info: ExportInfo }) {
  const [open, setOpen] = useState(false);
  const link = (name: string, file: string, label: string, icon: React.ReactNode, primary: boolean) => {
    const url = info.available ? serverDownloadUrl(name) : null;
    const style = cn(
      "inline-flex items-center gap-2 rounded-none px-3 py-[7px] text-[13px] font-bold no-underline",
      primary ? "bg-ink text-white hover:bg-[#2a2a2e]" : "border border-field bg-white text-ink hover:bg-chip",
    );
    return url ? (
      <a href={url} download={file} className={style}>
        {icon} {label}
      </a>
    ) : (
      <span aria-disabled="true" className="inline-flex items-center gap-2 rounded-none border border-line bg-chip px-3 py-[7px] text-[13px] font-bold text-off">
        {icon} {label}
      </span>
    );
  };
  return (
    <section aria-label="Download results" className="flex flex-col gap-2">
      <div className="flex flex-wrap gap-2">
        {link("download_h5ad", info.h5ad_name, "Download analyzed data (.h5ad)", <Download aria-hidden="true" size={14} />, true)}
        {link("download_report", info.report_name, "Download run report", <FileText aria-hidden="true" size={14} />, false)}
        {link("download_all", info.zip_name, "Download all (.zip)", <FileArchive aria-hidden="true" size={14} />, false)}
      </div>
      <span className="text-[13px] leading-snug text-muted">
        {info.available
          ? `Includes: ${info.includes.join(", ")}${info.reviewed ? ", your reviewed labels" : ""}. The .h5ad opens in Scanpy, CELLxGENE and Galaxy; the report holds the settings, a Methods paragraph and the run log. "Download all" adds every table as CSV (charts download one by one).`
          : info.reason}
      </span>
      {info.available && info.contents.length > 0 && (
        <div className="flex flex-col gap-2">
          <button
            type="button"
            aria-expanded={open}
            onClick={() => setOpen(!open)}
            className="flex w-fit items-center gap-1 text-[13px] font-bold text-ink hover:underline"
          >
            <ChevronDown aria-hidden="true" size={14} className={cn("transition-transform", !open && "-rotate-90")} />
            What&apos;s in the .h5ad file
          </button>
          {open && (
            <table aria-label="What's in the .h5ad file" className="w-full max-w-[1000px] border-collapse border border-line bg-chip text-[13px]">
              <tbody>
                {info.contents.map((c, i) => (
                  <tr key={`${c.part}-${i}`} className="border-t border-line first:border-t-0">
                    <th scope="row" className="w-[160px] px-3 py-[6px] text-left align-top font-bold text-ink">
                      {c.part}
                    </th>
                    <td className="w-[150px] px-3 py-[6px] align-top font-mono text-[12px] text-body">{c.name}</td>
                    <td className="px-3 py-[6px] align-top break-words text-body">{c.what}</td>
                  </tr>
                ))}
              </tbody>
            </table>
          )}
        </div>
      )}
    </section>
  );
}
