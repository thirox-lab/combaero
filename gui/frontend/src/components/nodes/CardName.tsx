/** A card's title on one line. Where the name is too long the type is cut and
 * its number stays: "Compres... 2", the part that tells two items apart. */
const CardName = ({
	name,
	className = "",
}: {
	name: string;
	className?: string;
}) => {
	const [, text, number] = name.match(/^(.*\S)(\s\d+)$/) ?? [null, name, ""];
	return (
		<span
			className={`flex min-w-0 max-w-full font-bold whitespace-pre ${className}`}
			title={name}
		>
			<span className="truncate">{text}</span>
			{number && <span className="shrink-0">{number}</span>}
		</span>
	);
};

export default CardName;
